import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mmp.MMPPropertyCalculator;
import com.actelion.research.chem.prediction.FastMolecularComplexityCalculator;
import com.actelion.research.chem.prediction.MolecularPropertyHelper;
import org.junit.jupiter.api.Test;

class MmpComplexityTest {
  private static final boolean PIN = true;

  private static StereoMolecule chain(int bonds, boolean alcohol, int offset) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i <= bonds; i++) m.addAtom(alcohol && i == bonds ? 8 : 6);
    for (int i = 0; i < bonds; i++) {
      int b = (i + offset) % bonds;
      m.addBond(b, b + 1, Molecule.cBondTypeSingle);
    }
    return m;
  }

  private static double mmp(StereoMolecule m) {
    return Double.parseDouble(new MMPPropertyCalculator().getCalculatedValue("complexity", m));
  }

  @Test
  void chains() {
    for (int b = 4; b <= 16; b++)
      for (boolean alcohol : new boolean[] {false, true}) {
        int k = Math.min(b / 2, 7);
        StereoMolecule m = chain(b, alcohol, 0);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        double expected = Math.log(alcohol ? 2 : 1) / k;
        assertEquals(expected, FastMolecularComplexityCalculator.assessComplexity(m), 2e-8);
        // Each previous root is retained in the pin, producing b-k+1 different lengths.
        assertEquals(PIN ? Math.log(b - k + 1) / k : expected, mmp(m), 5.1e-6, "bonds " + b);
      }
  }

  @Test
  void symmetricGraphs() {
    for (String s : new String[] {"CC(C)(C)C", "c1ccccc1"}) {
      StereoMolecule m = new SmilesParser().parseMolecule(s);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(0, FastMolecularComplexityCalculator.assessComplexity(m));
      int k = m.getBonds() / 2;
      assertEquals(PIN ? Math.log(k + 1) / k : 0, mmp(m), 5.1e-6);
    }
  }

  @Test
  void bondOrders() {
    for (int shift = 0; shift < 4; shift++) {
      StereoMolecule m = chain(4, false, shift);
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(0, FastMolecularComplexityCalculator.assessComplexity(m));
      if (PIN) assertTrue(mmp(m) > 0);
      else assertEquals(0, mmp(m));
    }
  }

  @Test
  void smallGraphs() {
    for (int n = 0; n <= 3; n++) {
      StereoMolecule m = chain(n, false, 0);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(0, FastMolecularComplexityCalculator.assessComplexity(m));
      if (!PIN) assertEquals(0, mmp(m));
      else if (n < 2) assertThrows(NegativeArraySizeException.class, () -> mmp(m));
      else assertThrows(ArrayIndexOutOfBoundsException.class, () -> mmp(m));
    }
  }

  @Test
  void freshAlcohol() {
    double expected = Math.log(2) / 2;
    assertEquals(
        PIN ? 0 : expected,
        FastMolecularComplexityCalculator.assessComplexity(chain(4, true, 0)),
        2e-8);
    assertEquals(
        PIN ? 0 : expected,
        MolecularPropertyHelper.calculateProperty(
            chain(4, true, 0), MolecularPropertyHelper.MOLECULAR_PROPERTY_COMPLEXITY),
        2e-8);
    if (PIN) assertThrows(NegativeArraySizeException.class, () -> mmp(chain(4, true, 0)));
    else assertEquals(expected, mmp(chain(4, true, 0)), 5.1e-6);
  }

  @Test
  void distinctPairs() {
    // Four different terminal elements yield six distinct two-bond paths.
    StereoMolecule m = new SmilesParser().parseMolecule("FC(Cl)(Br)I");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(Math.log(6) / 2, FastMolecularComplexityCalculator.assessComplexity(m), 2e-8);
    assertEquals(Math.log(6) / 2, mmp(m), 5.1e-6);
  }
}
