import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import org.junit.jupiter.api.Test;

class ClampedWaterTest {
  static final double R = .969, A = Math.toRadians(103.978), C = Math.toDegrees(-.006981317);

  // With the frozen OH extended by h, solve only for the second
  // stretch x in angstroms and the bend y in radians.
  static double[] minimum(double h) {
    double x = 0, y = 0;
    for (int i = 0; i < 8; i++) {
      double a = 7.880 * (1 - 6 * x + 14 * x * x), b = .210, d = .658 * (1 + 3 * C * y);
      double f = 7.880 * x * (1 - 3 * x + 14 * x * x / 3) + b * y;
      double g = .658 * y * (1 + 1.5 * C * y) + b * (h + x);
      double det = a * d - b * b;
      assertTrue(a > 0 && det > 0);
      x -= (d * f - b * g) / det;
      y -= (a * g - b * f) / det;
    }
    assertEquals(0, 7.880 * x * (1 - 3 * x + 14 * x * x / 3) + .210 * y, 1e-14);
    assertEquals(0, .658 * y * (1 + 1.5 * C * y) + .210 * (h + x), 1e-14);
    return new double[] {x, y};
  }

  static double bond(double x) {
    return 7.880 * x * x * (1 - 2 * x + 7 * x * x / 3) / 2;
  }

  static void exercise(String name, int axis, int frozen, double h, double stretch, double bend) {
    int free = 3 - frozen, next = (axis + 1) % 3;
    var m = new StereoMolecule();
    m.addAtom(8);
    for (int i = 1; i <= 2; i++) m.addBond(0, m.addAtom(1), Molecule.cBondTypeSingle);
    double[] p = new double[9];
    p[3 * frozen + axis] = R + h;
    p[3 * free + axis] = (R + stretch) * Math.cos(A + bend);
    p[3 * free + next] = (R + stretch) * Math.sin(A + bend);
    for (int i = 0; i < 3; i++) m.getAtomCoordinates(i).set(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var f = new ForceFieldMMFF94(m, name);
    f.setFixedAtoms(new int[] {frozen, 0});
    assertEquals(0, f.minimise());
    double[] q = new double[9];
    f.getState(q);
    for (int i = 0; i < 9; i++) if (i / 3 != free) assertEquals(p[i], q[i], 0);
    double[] delta = minimum(h);
    double x = delta[0], y = delta[1];
    double u = q[3 * free + axis], v = q[3 * free + next];
    assertEquals(0, q[3 * free + (axis + 2) % 3], 0);
    assertEquals(R + x, Math.hypot(u, v), 5e-5);
    assertEquals(A + y, Math.atan2(v, u), 5e-5);
    double energy =
        143.9325 * (bond(h) + bond(x) + .658 * y * y * (1 + C * y) / 2 + .210 * (h + x) * y);
    assertEquals(energy, f.getTotalEnergy(), 2e-7);
  }

  @Test
  void shiftedAngle() throws Exception {
    for (String name : new String[] {MMFF94, MMFF94S, MMFF94SPLUS}) {
      initialize(name);
      for (int axis = 0; axis < 3; axis++)
        for (int frozen : new int[] {1, 2})
          for (double h : new double[] {-.05, 0, .05})
            for (double stretch : new double[] {-.07, .07})
              for (double bend : new double[] {-.2, .2})
                exercise(name, axis, frozen, h, stretch, bend);
    }
  }
}
