import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.prediction.TotalSurfaceAreaPredictor;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class SurfaceIncrementTest {
  private final TotalSurfaceAreaPredictor model = new TotalSurfaceAreaPredictor();

  private static StereoMolecule standard(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    MoleculeStandardizer.standardize(m, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  // Hand assignments use model coefficients. These are arithmetic and atom
  // typing checks, not independent measurements of accessible surface.
  private void nonpolar(String smiles, double area, int... types) throws Exception {
    var m = standard(smiles);
    int[] expected = new int[20];
    for (int i : types) expected[i]++;
    assertEquals(types.length, m.getAtoms());
    assertArrayEquals(expected, Arrays.copyOf(model.getNonPolarAtomTypeCounts(m), 20), smiles);
    assertEquals(area, model.assessNonPolarSurfaceArea(m), 4 * Math.ulp((float) area), smiles);
    assertEquals(0, model.assessRelativePolarSurfaceArea(m));
  }

  @Test
  void carbonEnvironments() throws Exception {
    nonpolar("CC(C)(C)C", 4 * 19.01 - 3.09, 3, 12, 12, 12, 12);
    nonpolar("CC(C)=C(C)C", 2 * 4.71 + 4 * 19.01, 4, 4, 12, 12, 12, 12);
    nonpolar("C=C=C", 12.52 + 2 * 18.04, 5, 11, 11);
    nonpolar("CC#CC", 2 * 14.90 + 2 * 19.01, 6, 6, 12, 12);
    nonpolar("CC(C)C", 5.75 + 3 * 19.01, 7, 12, 12, 12);
    nonpolar("CC=CC", 2 * 13.25 + 2 * 19.01, 8, 8, 12, 12);
    nonpolar("C#C", 2 * 15.66, 9, 9);
    nonpolar("C1CC1", 3 * 13.76, 10, 10, 10);
    nonpolar("c1ccc2ccccc2c1", 2 * 5.09 + 8 * 12.21, 13, 13, 15, 15, 15, 15, 15, 15, 15, 15);
    nonpolar("Cc1ccccc1", 19.01 + 5.46 + 5 * 12.21, 12, 14, 15, 15, 15, 15, 15);
    nonpolar("FC(Cl)(Br)I", -3.09 + 13.10 + 22.17 + 25.38 + 33.03, 3, 16, 17, 18, 19);
  }

  private void polar(String smiles, double tpsa, double area, int... types) throws Exception {
    var m = standard(smiles);
    int[] expected = new int[43];
    for (int i : types) expected[i]++;
    assertArrayEquals(expected, Arrays.copyOf(model.getPolarAtomTypeCounts(m), 43), smiles);
    assertEquals(tpsa, model.assessPSA(m), 4 * Math.ulp((float) tpsa), smiles);
    assertEquals(area, model.assessPolarSurfaceArea(m), 4 * Math.ulp((float) area), smiles);
    float total = model.assessTotalSurfaceArea(m);
    for (int i = 0; i < m.getAllAtoms(); i++) m.setAtomZ(i, i % 2 == 0 ? 2 : -2);
    assertEquals(total, model.assessTotalSurfaceArea(m));
  }

  @Test
  void nitrogenEnvironments() throws Exception {
    polar("CN(C)C", 3.24, 3.55, 0);
    polar("CN=C", 12.36, 11.51, 1);
    polar("CC#N", 23.79, 13.56, 2);
    polar("C1CN1C", 3.01, 1.55, 5);
    polar("C1CN1", 21.94, 21.62, 7);
    polar("N=C", 23.85, 15.60, 8);
    polar("n1ccccc1", 12.89, 10.97, 18);
    polar("Cn1cccc1", 4.93, 6.87, 20);
    polar("C1=CC=[N+]([O-])C=C1", 8.39 + 17.07, 1.22 + 13.04, 21, 28);
    polar("N1C=CC=C1", 15.79, 13.99, 22);
    polar("C[n+]1ccccc1", 3.88, 2.76, 24);
  }

  @Test
  void chalcogensAndPhosphorus() throws Exception {
    polar("COC", 9.23, 10, 26);
    polar("C1CO1", 12.53, 17.65, 27);
    polar("C1CSC1", 25.30, 17.49, 32);
    polar("C=S", 32.09, 28, 33);
    polar("CS(=O)C", 19.21 + 17.07, 9.68 + 13.04, 34, 28);
    polar("CS(=O)(=O)C", 8.38 + 2 * 17.07, 2.50 + 2 * 13.04, 35, 28, 28);
    polar("CS", 38.80, 22.61, 36);
    polar("Cc1ccsc1", 28.24, 20.36, 37);
    polar("CP(C)C", 13.59, 0, 39);
    polar("CP=C", 34.14, 0, 40);
    polar(
        "COP(=O)(O)O",
        9.23 + 17.07 + 2 * 20.23 + 9.81,
        10 + 13.04 + 2 * 13.10 + 3.98,
        26,
        28,
        29,
        29,
        41);
    polar("C[PH](=O)C", 23.47 + 17.07, 8.45 + 13.04, 42, 28);
  }

  @Test
  void signedRegression() throws Exception {
    String s = "CCCC[N+](CCCC)(CCCC)CCCC";
    polar(s, 0, -7.62, 10);
    var m = standard(s);
    double total = 12 * 13.76 + 4 * 19.01 - 7.62;
    assertEquals(total, model.assessTotalSurfaceArea(m), 2e-5);
    assertEquals(-7.62 / total, model.assessRelativePolarSurfaceArea(m), 1e-8);
  }
}
