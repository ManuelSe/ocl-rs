import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.SymmetryCorrectedRMSDCalculator;
import com.actelion.research.chem.docking.ScoringTask;
import com.actelion.research.chem.docking.scoring.plp.PLPTerm;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import java.util.Map;
import org.junit.jupiter.api.Test;

class DockingTest {
  private static StereoMolecule points(String smiles, Coordinates... xyz) {
    var m = Runner.parse(smiles);
    m.ensureHelperArrays(Molecule.cHelperParities);
    assertEquals(xyz.length, m.getAtoms());
    for (int i = 0; i < xyz.length; i++) m.getAtomCoordinates(i).set(xyz[i]);
    return m;
  }

  private static StereoMolecule carbon(double x, double y, double z) {
    return points("C", new Coordinates(x, y, z));
  }

  private static double score(StereoMolecule receptor, StereoMolecule ligand) {
    return ScoringTask.calcScore(receptor, ligand, types(receptor), types(ligand));
  }

  private static int[] types(StereoMolecule m) {
    int[] types = new int[m.getAtoms()];
    for (int i = 0; i < types.length; i++)
      types[i] = InteractionAtomTypeCalculator.getAtomType(m, i);
    return types;
  }

  @Test
  void fixedPosePairSumAndReferenceFrame() {
    var receptor = carbon(0, 0, 0);
    var contact = carbon(4, 0, 0);
    var clash = carbon(2, 0, 0);
    double favorable = score(receptor, contact);
    double repulsive = score(receptor, clash);
    assertTrue(Double.isFinite(favorable) && Double.isFinite(repulsive));
    assertTrue(repulsive > favorable);
    assertNotEquals(0.0, favorable);
    assertEquals(0.0, score(receptor, carbon(10, 0, 0)));
    assertEquals(favorable, ScoringTask.calcScore(receptor, types(contact)[0],
        contact.getAtomCoordinates(0), types(receptor)));
    assertEquals(favorable, score(carbon(1, -6, 9), carbon(1, -2, 9)));
    var both = points("C.C", new Coordinates(4, 0, 0), new Coordinates(0, 0, 2));
    assertEquals(favorable + repulsive, score(receptor, both));
    assertEquals(favorable + repulsive, score(both, receptor));
  }

  private static double evaluate(Map<String, Double> term, double r, double[] gradient) {
    return PLPTerm.create(new Conformer(carbon(0, 0, 0)),
        new Conformer(carbon(0, 0, r)), 0, 0, term).getFGValue(gradient);
  }

  private static void profile(Map<String, Double> term, double a, double b, double c,
                              double d, double depth) {
    double[] distances = {a / 2, a, (a + b) / 2, b, (b + c) / 2, c, (c + d) / 2, d, d + 1};
    double[] values = {10, 0, -depth / 2, -depth, -depth, -depth, -depth / 2, 0, 0};
    for (int i = 0; i < distances.length; i++) {
      double r = distances[i];
      double[] grad = {1, 2, 3};
      assertEquals(values[i], evaluate(term, r, grad), 1e-13);
      if (i == 1 || i == 3 || i == 5 || i == 7) continue; // corners
      assertEquals(1, grad[0]);
      assertEquals(2, grad[1]);
      for (double h : new double[] {1e-3, 1e-5}) {
        double diff = (evaluate(term, r + h, new double[3])
            - evaluate(term, r - h, new double[3])) / (2 * h);
        assertEquals(diff, grad[2] - 3, 1e-8);
      }
    }
  }

  @Test
  void piecewiseScoreAndLigandGradient() {
    profile(PLPTerm.NONPOLAR_TERM, 3.4, 3.6, 4.5, 5.5, 0.4);
    profile(PLPTerm.BURIED_TERM, 3.4, 3.6, 4.5, 5.5, 0.1);
    profile(PLPTerm.HBOND_TERM, 2.3, 2.6, 3.1, 3.4, 1);
    profile(PLPTerm.METAL_TERM, 1.4, 2.2, 2.6, 2.8, 1);
  }

  private static double rmsd(StereoMolecule a, StereoMolecule b) {
    return new SymmetryCorrectedRMSDCalculator(new Conformer(a), new Conformer(b)).calculate();
  }

  @Test
  void assignmentCorrectsPermutationButPreservesPoseAndType() {
    var a = new Coordinates(0, 0, 0);
    var b = new Coordinates(1.5, 0, 0);
    var ethane = points("CC", a, b);
    var reversed = points("CC", b, a);
    assertEquals(0, rmsd(ethane, reversed));
    assertEquals(1.5, rmsd(points("CO", a, b), points("CO", b, a)));
    var shifted = points("CC", new Coordinates(1.5, 3, 4), new Coordinates(0, 3, 4));
    assertEquals(5, rmsd(ethane, shifted));
    assertEquals(5, rmsd(shifted, ethane));
    assertEquals(Math.sqrt(0.5), rmsd(ethane, points("CC", b, new Coordinates(0, 1, 0))));
  }
}
