import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphUtilityConstructionTest {
  static final class ByElement extends AtomComparator {
    ByElement(Molecule m) {
      super();
      mol_ = m;
    }

    @Override
    public int compare(Object a, Object b) {
      return Integer.compare(mol_.getAtomicNo((Integer) a), mol_.getAtomicNo((Integer) b));
    }
  }

  @Test
  @SuppressWarnings("unchecked")
  void comparatorBinding() {
    var m = new SmilesParser().parseMolecule("OCCN");
    var order = new Integer[] {0, 1, 2, 3};
    var comparator = new ByElement(m);
    Arrays.sort(order, comparator);
    assertArrayEquals(new Integer[] {1, 2, 3, 0}, order);
    m.setAtomicNo(0, 5);
    Arrays.sort(order, comparator);
    assertArrayEquals(new Integer[] {0, 1, 2, 3}, order);
    assertEquals(0, comparator.compare(1, 2));
  }

  @Test
  void utilityConstructionHasNoGraphEffect() throws Exception {
    var m = new SmilesParser().parseMolecule("C[NH3+]");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var before = m.getIDCode();
    assertNotNull(new AtomFunctionAnalyzer());
    assertNotNull(new MoleculeNeutralizer());
    assertNotNull(new MoleculeStandardizer());
    assertNotNull(new NamedSubstituents());
    assertEquals(before, m.getIDCode());
    assertEquals(1, m.getAtomCharge(1));
    assertEquals(0, MoleculeNeutralizer.neutralizeChargedMolecule(m));
    MoleculeStandardizer.standardize(m, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(0, m.getAtomCharge(1));
    assertEquals(2, m.getImplicitHydrogens(1));
    assertTrue(AtomFunctionAnalyzer.isAmine(m, 1));
    assertNotNull(NamedSubstituents.getSubstituent("Methyl"));
    assertEquals(new SmilesParser().parseMolecule("CN").getIDCode(), m.getIDCode());
  }

  @SuppressWarnings("deprecation")
  @Test
  void legacyHydrogenAssembler() {
    for (String smiles : new String[] {"CC", "CO", "CN", "C=C", "C#C"}) {
      var a = new SmilesParser().parseMolecule(smiles);
      var b = new StereoMolecule(a);
      int n = switch (smiles) {
        case "CC" -> 6;
        case "CN" -> 5;
        case "C#C" -> 2;
        default -> 4;
      };
      assertEquals(n, new AtomAssembler(a).addImplicitHydrogens());
      assertEquals(n, new HydrogenAssembler(b).addImplicitHydrogens());
      assertEquals(n + 2, a.getAllAtoms());
      assertEquals(n + 1, a.getAllBonds());
      assertEquals(a.getIDCode(), b.getIDCode());
    }
  }
}
