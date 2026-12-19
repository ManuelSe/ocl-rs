import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.phesa.DescriptorHandlerShape;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.SimilarityMode;
import org.junit.jupiter.api.Test;

class ModelAuditTest {
  private static MMFFMolecule pair() throws Exception {
    var m = new SmilesParser().parseMolecule("[Na+].[Cl-]");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(3, 0, 0);
    var mm = new MMFFMolecule(m);
    assertEquals(93, mm.getAtomType(0));
    assertEquals(90, mm.getAtomType(1));
    return mm;
  }

  private static double[] displaced(int atom) {
    double[] xyz = {0, 0, 0, 3, 0, 0};
    xyz[3 * atom + 1] = 3;
    xyz[3 * atom + 2] = 4;
    return xyz;
  }

  private static double[] analytic(int atom, double k) {
    double[] g = new double[6];
    g[3 * atom + 1] = 2.7 * k;
    g[3 * atom + 2] = 3.6 * k;
    return g;
  }

  private static double[] gradient(EnergyTerm term, int atom) {
    double[] g = new double[6];
    term.getGradient(displaced(atom), g);
    return g;
  }

  private static void checkEnergy(EnergyTerm term, int atom, double k) {
    assertEquals(0, term.getEnergy(new double[] {0, 0, 0, 3, 0, 0}));
    double[] xyz = displaced(atom);
    assertEquals(10.125 * k, term.getEnergy(xyz));
    for (double h : new double[] {1e-4, 1e-5}) {
      double[] numeric = new double[6];
      for (int i = 0; i < xyz.length; i++) {
        double[] plus = xyz.clone();
        double[] minus = xyz.clone();
        plus[i] += h;
        minus[i] -= h;
        numeric[i] = (term.getEnergy(plus) - term.getEnergy(minus)) / (2 * h);
      }
      assertArrayEquals(analytic(atom, k), numeric, 1e-7);
    }
  }

  @Test
  void springEnergyDerivatives() throws Exception {
    var m = pair();
    for (double k : new double[] {1, 2, 50}) {
      var all = new MMFFPositionConstraint(m, k, 0.5);
      var external = new MMFFExternalPositionConstraint(m, 0, new double[3], k, 0.5);
      checkEnergy(all, 0, k);
      checkEnergy(external, 0, k);
      if (k == 1) {
        assertArrayEquals(analytic(0, k), gradient(all, 0), 1e-12);
        assertArrayEquals(analytic(0, k), gradient(external, 0), 1e-12);
      }
    }
  }

  @Test
  void missingSpringFactor() throws Exception {
    var m = pair();
    // force-001. Atom zero eliminates the independent indexing error.
    for (double k : new double[] {2, 50}) {
      var all = new MMFFPositionConstraint(m, k, 0.5);
      var external = new MMFFExternalPositionConstraint(m, 0, new double[3], k, 0.5);
      assertArrayEquals(analytic(0, 1), gradient(all, 0), 1e-12, "review changed gradient");
      assertArrayEquals(analytic(0, 1), gradient(external, 0), 1e-12, "review changed gradient");
    }
  }

  @Test
  void externalAtomControl() throws Exception {
    var m = pair();
    var external = new MMFFExternalPositionConstraint(m, 1, new double[] {3, 0, 0}, 1, 0.5);
    checkEnergy(external, 1, 1);
    assertEquals(0, external.getEnergy(displaced(0)));
    assertArrayEquals(analytic(1, 1), gradient(new MMFFPositionConstraint(m, 1, 0.5), 1), 1e-12);
  }

  @Test
  void externalGradientOffset() throws Exception {
    // force-002. Unit k eliminates the independent spring factor error.
    var external = new MMFFExternalPositionConstraint(pair(), 1, new double[] {3, 0, 0}, 1, 0.5);
    assertArrayEquals(new double[] {0, 0, 2.7, 3.6, 0, 0}, gradient(external, 1), 1e-12,
        "review changed gradient offsets");
  }

  private static boolean rejectsPlanarEthanol(DescriptorHandlerShape h) {
    var m = new SmilesParser().parseMolecule("CCO");
    assertFalse(m.is3D());
    return h.calculationFailed(h.createDescriptor(m));
  }

  private static DescriptorHandlerShape configured() {
    var h = new DescriptorHandlerShape(true);
    h.getPhesaSetting().setPpWeight(0.25);
    h.getPhesaSetting().setSimMode(SimilarityMode.TVERSKY);
    return h;
  }

  @Test
  void singlePoseControl() {
    var h = configured();
    assertTrue(rejectsPlanarEthanol(h));
    assertFalse(rejectsPlanarEthanol(new DescriptorHandlerShape(false)));
    assertEquals(0.25, h.getPhesaSetting().getPpWeight());
    assertEquals(SimilarityMode.TVERSKY, h.getPhesaSetting().getSimMode());
  }

  @Test
  void threadCopyDropsSettings() {
    // shape-003. A future deep copy must preserve both mode and settings.
    var h = configured();
    var copy = h.getThreadSafeCopy();
    assertNotSame(h, copy);
    assertNotSame(h.getPhesaSetting(), copy.getPhesaSetting());
    assertEquals(0.5, copy.getPhesaSetting().getPpWeight());
    assertEquals(SimilarityMode.TANIMOTO, copy.getPhesaSetting().getSimMode());
    assertFalse(rejectsPlanarEthanol(copy), "review changed thread copy");
    assertTrue(rejectsPlanarEthanol(h));
  }
}
