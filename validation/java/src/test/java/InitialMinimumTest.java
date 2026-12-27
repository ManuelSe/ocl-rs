import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

class InitialMinimumTest {
  // force-007. The original line search rejects an exact zero slope.
  private static final boolean PIN = true;

  @BeforeAll
  static void setup() {
    for (var variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) initialize(variant);
  }

  private static StereoMolecule pair(int atomicNo, double length, int axis) {
    var m = new StereoMolecule();
    m.addAtom(atomicNo);
    m.addAtom(atomicNo);
    m.addBond(0, 1, StereoMolecule.cBondTypeSingle);
    m.ensureHelperArrays(StereoMolecule.cHelperCIP);
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1)
        .set(axis == 0 ? length : 0, axis == 1 ? length : 0, axis == 2 ? length : 0);
    return m;
  }

  private static void unchangedMinimum(ForceFieldMMFF94 f) {
    double[] before = f.getCurrentPositions();
    double energy = f.getTotalEnergy();
    int[] calls = {0};
    f.addListener(() -> calls[0]++);
    assertEquals(PIN ? 2 : 0, f.minimise());
    assertEquals(1, calls[0]);
    assertEquals(energy, f.getTotalEnergy());
    assertArrayEquals(before, f.getCurrentPositions());
    assertEquals(PIN ? 2 : 0, f.run_minimiser(1, 1e-12, 1e-8));
    assertArrayEquals(before, f.getCurrentPositions());
  }

  @Test
  void exactInitialMinimum() throws Exception {
    // Halogen fallback radii from covrad.csv. For identical atoms the electronegativity correction
    // is zero.
    int[] z = {9, 17, 35, 53};
    double[] radius = {.74, 1.01, 1.15, 1.33};
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS))
      for (int i = 0; i < z.length; i++)
        for (int axis = 0; axis < 3; axis++)
          for (int sign : new int[] {-1, 1}) {
            double r = 2 * radius[i];
            var field = new ForceFieldMMFF94(pair(z[i], sign * r, axis), variant);
            var terms = BondStretch.findIn(table(variant), field.getMMFFMolecule());
            assertEquals(1, terms.size());
            assertEquals(r, terms.getFirst().r0);
            assertTrue(terms.getFirst().kb > 0);
            assertEquals(0, field.getTotalEnergy());
            double[] grad = new double[6];
            field.addGradient(grad);
            assertArrayEquals(new double[6], grad);
            for (double delta : new double[] {-0.01, 0.01}) {
              double[] p = field.getCurrentPositions();
              p[axis + 3] += delta;
              assertTrue(field.getTotalEnergy(p) > 0);
            }
            unchangedMinimum(field);
          }

    // A constant shift of the energy origin leaves the minimum unchanged.
    for (double offset : new double[] {-9.25, 3.75}) {
      var shifted = new ForceFieldMMFF94(pair(17, 2.02, 0), MMFF94);
      shifted.addEnergyTerm(
          new EnergyTerm() {
            public double getEnergy(double[] p) {
              return offset;
            }

            public double getEnergy(
                double[] p, StringBuilder detail, String id, boolean skipHydrogen) {
              return offset;
            }

            public void getGradient(double[] p, double[] gradient) {}
          });
      assertEquals(offset, shifted.getTotalEnergy());
      unchangedMinimum(shifted);
    }

    // No movement is permitted with every atom fixed, even away from r0.
    var frozen = new ForceFieldMMFF94(pair(17, 2.08, 0), MMFF94);
    assertTrue(frozen.getTotalEnergy() > 0);
    frozen.setFixedAtoms(new int[] {1, 0});
    unchangedMinimum(frozen);
  }

  @Test
  void convergenceControls() throws Exception {
    // At a linear H-O-H start, bending the molecule lowers its energy even
    // though the projected gradient vanishes. O-H r0 is from bond.csv, 31/70.
    var water = new StereoMolecule();
    water.addAtom(8);
    for (int i = 0; i < 2; i++) water.addBond(0, water.addAtom(1), StereoMolecule.cBondTypeSingle);
    water.ensureHelperArrays(StereoMolecule.cHelperCIP);
    water.getAtomCoordinates(0).set(0, 0, 0);
    // Include a diagonal whose normalized dot product can round away from -1.
    for (double[] xy : new double[][] {{0.969, 0}, {0.68, 0.68}}) {
      water.getAtomCoordinates(1).set(-xy[0], -xy[1], 0);
      water.getAtomCoordinates(2).set(xy[0], xy[1], 0);
      var linear = new ForceFieldMMFF94(water, MMFF94);
      linear.setFixedAtoms(new int[] {1, 2});
      var bent = linear.getCurrentPositions();
      bent[1] = 1e-5;
      assertTrue(linear.getTotalEnergy(bent) < linear.getTotalEnergy());
      assertEquals(2, linear.minimise());
    }

    for (int axis = 0; axis < 3; axis++)
      for (double displacement : new double[] {-.04, .04}) {
        var f = new ForceFieldMMFF94(pair(17, 2.02 + displacement, axis), MMFF94);
        f.setFixedAtoms(new int[] {0});
        double start = f.getTotalEnergy();
        assertTrue(start > 0);
        assertEquals(0, f.minimise(200, 1e-8, 1e-10));
        double[] p = f.getCurrentPositions();
        assertArrayEquals(new double[3], Arrays.copyOf(p, 3));
        assertEquals(2.02, p[3 + axis], 1e-6);
        assertTrue(f.getTotalEnergy() < 1e-10);
      }

    var equilibrium = new ForceFieldMMFF94(pair(17, 2.02, 0), MMFF94);
    assertEquals(1, equilibrium.minimise(0, 1e-4, 1e-6));
    assertEquals(2, equilibrium.minimise(10, 0.0, 1e-6));
    equilibrium.interrupt();
    assertEquals(1, equilibrium.minimise());

    // The bond term suppresses its Cartesian gradient if the norm rounds to zero.
    for (double length : new double[] {0.0, 1e-200}) {
      var collapsed = new ForceFieldMMFF94(pair(17, length, 0), MMFF94);
      assertArrayEquals(new double[] {0, 0, 0, length, 0, 0}, collapsed.getCurrentPositions());
      assertTrue(collapsed.getTotalEnergy() > 1);
      assertEquals(2, collapsed.minimise());
    }
  }
}
