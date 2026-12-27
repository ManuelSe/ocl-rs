import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.ForceField;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import java.util.*;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

class MmffInputOrderTest {
  // force-009
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);

  @BeforeAll
  static void setup() {
    for (String name : VARIANTS) initialize(name);
  }

  private static StereoMolecule water(int oxygen, boolean reverse) {
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) m.addAtom(i == oxygen ? 8 : 1);
    int first = (oxygen + 1) % 3, second = (oxygen + 2) % 3;
    for (int h : new int[] {first, second})
      m.addBond(reverse ? h : oxygen, reverse ? oxygen : h, cBondTypeSingle);
    m.getAtomCoordinates(first).set(1, 0, 0);
    m.getAtomCoordinates(second).set(0, 1, 0);
    return m;
  }

  private static double[] xyz(StereoMolecule m) {
    double[] out = new double[9];
    for (int i = 0; i < 3; i++) {
      out[3 * i] = m.getAtomX(i);
      out[3 * i + 1] = m.getAtomY(i);
      out[3 * i + 2] = m.getAtomZ(i);
    }
    return out;
  }

  // MMFF94 H-O-H parameters from bond.csv, angle.csv and stbn.csv.
  private static double stretch(double r) {
    double x = r - 0.969;
    return radial(7.880, x);
  }

  private static double energy(double r, double theta) {
    double d = theta - 103.978;
    double bend = 143.9325 * 0.658 * Math.pow(Math.toRadians(d), 2) * (1 - 0.006981317 * d) / 2;
    double couple = 143.9325 * Math.toRadians(d) * 0.210 * (1 + r - 2 * 0.969);
    return stretch(1) + stretch(r) + bend + couple;
  }

  @Test
  void freshMolecules() throws Exception {
    assertEquals(720, permutations(new int[6], 0, 0));
    for (String name : VARIANTS) {
      var carbon = new StereoMolecule();
      carbon.addAtom(6);
      if (PIN) assertEquals(0, new ForceFieldMMFF94(carbon, name).getTotalEnergy());
      else assertThrows(IllegalArgumentException.class, () -> new ForceFieldMMFF94(carbon, name));
      for (int oxygen = 0; oxygen < 3; oxygen++)
        for (boolean reverse : new boolean[] {false, true}) {
          var m = water(oxygen, reverse);
          double[] input = xyz(m);
          var field = new ForceFieldMMFF94(m, name);
          ForceField api = field;
          double[] sorted = xyz(m);
          int[] map = {0, 1, 2};
          map[0] = oxygen;
          map[oxygen] = 0;
          assertArrayEquals(map, field.getMMFFMolecule().getHydrogenMap());
          assertEquals(8, m.getAtomicNo(0));
          assertEquals(3, field.size());
          double[] state = new double[9];
          field.getState(state);
          assertArrayEquals(PIN ? input : sorted, state);
          assertArrayEquals(PIN ? sorted : input, api.getCurrentPositions());
          double right = energy(1, 90);
          assertEquals(right, api.getTotalEnergy(sorted), 1e-12);
          assertEquals(
              PIN && oxygen != 0 ? energy(Math.sqrt(2), 45) : right, api.getTotalEnergy(), 1e-12);
          // Minimise reloads the internal state from the sorted molecule.
          api.setFixedAtoms(new int[] {oxygen});
          assertEquals(0, api.minimise());
          assertTrue(api.getTotalEnergy() < 1e-8);
          var after = api.getCurrentPositions();
          for (int i = 0; i < 3; i++) {
            double r = Math.hypot(after[3 * i], after[3 * i + 1]);
            assertEquals(i == oxygen ? 0 : 0.969, r, i == oxygen ? 0 : 1e-6);
            assertEquals(0, after[3 * i + 2]);
          }
        }
    }
  }

  private static int permutations(int[] order, int depth, int used) throws Exception {
    if (depth < 6) {
      int checked = 0;
      for (int i = 0; i < 6; i++)
        if ((used & (1 << i)) == 0) {
          order[depth] = i;
          checked += permutations(order, depth + 1, used | (1 << i));
        }
      return checked;
    }
    // Isolate the five C-O, C-H and O-H stretches of the same methanol geometry.
    double[][] coordinates = {
      {0, 0, 0}, {1.43, 0, 0}, {-1.1, 0, 0}, {0, 1.1, 0}, {0, 0, 1.1}, {1.43, -0.98, 0}
    };
    var m = new StereoMolecule();
    int[] site = new int[6];
    double[] input = new double[18];
    for (int i = 0; i < 6; i++) {
      int index = order[i];
      site[index] = m.addAtom(index == 0 ? 6 : index == 1 ? 8 : 1);
      double[] p = coordinates[index];
      m.getAtomCoordinates(i).set(p[0], p[1], p[2]);
      System.arraycopy(p, 0, input, 3 * i, 3);
    }
    for (int i = 1; i < 6; i++) m.addBond(site[i == 5 ? 1 : 0], site[i], cBondTypeSingle);
    ForceField f =
        new ForceFieldMMFF94(
            m,
            MMFF94,
            Map.of(
                "angle bend",
                false,
                "electrostatic",
                false,
                "out of plane",
                false,
                "stretch bend",
                false,
                "torsion angle",
                false,
                "van der waals",
                false));
    double expected = radial(5.047, 0.012) + 3 * radial(4.766, 0.007) + radial(7.794, 0.008);
    boolean aligned = site[0] < 2 && site[1] < 2;
    assertEquals(!PIN || aligned, Arrays.equals(input, f.getCurrentPositions()));
    if (PIN && !aligned) assertNotEquals(expected, f.getTotalEnergy(), 1e-12);
    else assertEquals(expected, f.getTotalEnergy(), 1e-12);
    return 1;
  }

  private static double radial(double k, double d) {
    return 143.9325 * k * (d * d / 2 - d * d * d + 7 * Math.pow(d, 4) / 6);
  }

  @Test
  void preparedWater() throws Exception {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP})
      for (int o = 0; o < 3; o++) {
        var m = water(o, false);
        m.ensureHelperArrays(level);
        var sorted = xyz(m);
        var f = new ForceFieldMMFF94(m, MMFF94);
        ForceField api = f;
        assertArrayEquals(sorted, api.getCurrentPositions());
        assertEquals(energy(1, 90), api.getTotalEnergy(), 1e-12);
        assertEquals(api.getTotalEnergy(), api.getTotalEnergy(api.getCurrentPositions()));
        var detail = new StringBuilder();
        assertEquals(api.getTotalEnergy(), f.getTotalEnergy(detail, false));
        var rows = detail.toString().lines().toList();
        assertEquals(5, rows.size());
        assertEquals(
            List.of("angleBend", "bondStretch", "bondStretch", "stretchBend"),
            rows.subList(1, 5).stream().map(s -> s.split("\t")[1]).toList());
        detail.setLength(0);
        assertEquals(0, f.getTotalEnergy(detail, true));
        assertEquals(1, detail.toString().lines().count());
        int[] calls = {0};
        api.addListener(() -> calls[0]++);
        api.interrupt();
        assertEquals(1, api.minimise());
        assertEquals(1, calls[0]);
        assertArrayEquals(sorted, api.getCurrentPositions());
        var carbon = new StereoMolecule();
        carbon.addAtom(6);
        carbon.ensureHelperArrays(level);
        assertThrows(IllegalArgumentException.class, () -> new ForceFieldMMFF94(carbon, MMFF94));
      }
  }
}
