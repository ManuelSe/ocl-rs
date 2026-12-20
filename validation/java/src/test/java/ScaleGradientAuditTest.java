import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.EnergyTerm;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import java.util.Map;
import org.junit.jupiter.api.Test;

class ScaleGradientAuditTest {
  // One isolated atom and a smooth external term E = 5 x^2.
  private static ForceFieldMMFF94 quadratic(double x) throws Exception {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    var m = new SmilesParser().parseMolecule("[Na+]");
    var f = new ForceFieldMMFF94(m, ForceFieldMMFF94.MMFF94);
    f.setState(new double[] {x, 0, 0});
    assertEquals(0, f.getTotalEnergy());
    f.addEnergyTerm(
        new EnergyTerm() {
          public double getEnergy(double[] pos) {
            return 5 * pos[0] * pos[0];
          }

          public double getEnergy(
              double[] pos, StringBuilder detail, String id, boolean skipHydrogen) {
            return getEnergy(pos);
          }

          public void getGradient(double[] pos, double[] gradient) {
            gradient[0] += 10 * pos[0];
          }
        });
    return f;
  }

  private static void check(double x, double applied, double reported) throws Exception {
    var f = quadratic(x);
    assertEquals(5 * x * x, f.getTotalEnergy());
    double scale = f.updateGradient();
    var g = new double[] {0, 7, -2};
    f.addGradient(g);
    assertArrayEquals(new double[] {10 * x * applied, 7, -2}, g, 1e-12);
    assertEquals(reported, scale, 1e-15);
    assertArrayEquals(new double[] {x, 0, 0}, f.getCurrentPositions());
  }

  @Test
  void ordinaryScale() throws Exception {
    for (double x : new double[] {0, 1, 9.99, 10, -20}) check(x, 0.1, 0.1);
    assertEquals(0, quadratic(20).run_minimiser(1, 2.5, 1e-8));
    assertEquals(1, quadratic(20).run_minimiser(1, 0.1, 1e-8));
    var f = quadratic(20);
    assertEquals(0, f.run_minimiser(20, 1e-5, 1e-8));
    assertEquals(0, f.getTotalEnergy(), 1e-12);
  }

  @Test
  void highGradientScale() throws Exception {
    // force-003. Pin returns the second multiplier alone.
    for (double x : new double[] {10.01, 20, 100}) check(x, 0.01, 0.1);
    check(101, 0.005, 0.05);
    check(201, 0.0025, 0.025);
  }

  @Test
  void oneStepConvergence() throws Exception {
    var f = quadratic(20);
    assertEquals(0, f.run_minimiser(1, 0.5, 1e-8));
    assertEquals(1620, f.getTotalEnergy(), 1e-10);
    assertArrayEquals(new double[] {18, 0, 0}, f.getCurrentPositions(), 1e-12);
  }

  @Test
  void ionPairScale() throws Exception {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    var m = new SmilesParser().parseMolecule("[Na+].[Cl-]");
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(1.5, 0, 0);
    var f = new ForceFieldMMFF94(m, ForceFieldMMFF94.MMFF94, Map.of("van der waals", false));
    assertEquals(-332.0716 / 1.55, f.getTotalEnergy(), 1e-10);
    double scale = f.updateGradient();
    double slope = 332.0716 / (1.55 * 1.55);
    var g = new double[6];
    f.addGradient(g);
    assertArrayEquals(new double[] {-0.01 * slope, 0, 0, 0.01 * slope, 0, 0}, g, 1e-12);
    assertEquals(0.1, scale, 1e-15);
  }
}
