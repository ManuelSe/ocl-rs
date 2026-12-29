import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.prediction.*;
import org.junit.jupiter.api.Test;

class BoronSurfaceTest {
  private static final boolean PIN = true;
  private final TotalSurfaceAreaPredictor model = new TotalSurfaceAreaPredictor();

  private static StereoMolecule standard(String smiles) throws Exception {
    StereoMolecule m = new SmilesParser().parseMolecule(smiles);
    MoleculeStandardizer.standardize(m, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private void methylborane(StereoMolecule m, int special) {
    m.ensureHelperArrays(Molecule.cHelperRings);
    int b = 0;
    while (b < m.getAtoms() && m.getAtomicNo(b) != 5) b++;
    assertTrue(b < m.getAtoms());
    assertEquals(2, m.getAllHydrogens(b));
    assertEquals(1, m.getNonHydrogenNeighbourCount(b));
    assertEquals(1 + special, m.getConnAtoms(b));
    int[] counts = model.getNonPolarAtomTypeCounts(m);
    int type = PIN && special != 0 ? (special == 1 ? 21 : 0) : 1;
    assertEquals(1, counts[type]);
    assertEquals(1, counts[12]);
    double contribution = type == 21 ? 0 : type == 0 ? 7.85 : 20.62;
    assertEquals(19.01 + contribution, model.assessTotalSurfaceArea(m), 4e-6);
    assertEquals(0, model.assessPolarSurfaceArea(m));
    var detail = model.getDetail(m);
    int found = 0;
    for (int i = 0; i < detail.getSize(); i++)
      if (detail.getStringAt(i).contains("[BH2]-*")) found++;
    assertEquals(type == 1 ? 1 : 0, found);
  }

  private void isotopeMasses(StereoMolecule m, String smiles) {
    int[] seen = new int[4];
    for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomicNo(i) == 1) seen[m.getAtomMass(i)]++;
    assertEquals(smiles.split("2H", -1).length - 1, seen[2]);
    assertEquals(smiles.split("3H", -1).length - 1, seen[3]);
  }

  @Test
  void isotopes() throws Exception {
    for (String s : new String[] {"CB[2H]", "[3H]BC", "CB([2H])[2H]", "[2H]B([3H])C"}) {
      int special = s.contains("(") ? 2 : 1;
      var m = standard(s);
      methylborane(m, special);
      isotopeMasses(m, s);
      var canonical = new IDCodeParser(false).getCompactMolecule(m.getIDCode());
      methylborane(canonical, special);
      isotopeMasses(canonical, s);
      StereoMolecule file = new StereoMolecule();
      assertTrue(new MolfileParser().parse(file, new MolfileCreator(m).getMolfile()));
      MoleculeStandardizer.standardize(file, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
      methylborane(file, special);
      isotopeMasses(file, s);
    }
  }

  @Test
  void ordinaryHydrogens() throws Exception {
    var m = standard("CB");
    methylborane(m, 0);
    for (int i = 0; i < 2; i++) {
      m.addBond(1, m.addAtom(1), Molecule.cBondTypeSingle);
      methylborane(m, 0);
      assertEquals(i + 3, m.getAllAtoms());
    }
    assertEquals(3 * 19.01 + 7.85, model.assessNonPolarSurfaceArea(standard("CB(C)C")), 8e-6);
    assertEquals(4 * 13.10 + .04, model.assessNonPolarSurfaceArea(standard("F[B-](F)(F)F")), 6e-6);
  }

  @Test
  void polarFraction() throws Exception {
    for (String s : new String[] {"OB", "OB[2H]", "OB([3H])[3H]"}) {
      var m = standard(s);
      assertEquals(20.23, model.assessPSA(m), 2e-6);
      assertEquals(13.10, model.assessPolarSurfaceArea(m), 2e-6);
      double b = !PIN || s.equals("OB") ? 20.62 : s.contains("(") ? 7.85 : 0;
      assertEquals(b, model.assessNonPolarSurfaceArea(m), 2e-6);
      assertEquals(13.10 / (13.10 + b), model.assessRelativePolarSurfaceArea(m), 1e-7);
    }
  }

  @Test
  void unsupportedTypes() throws Exception {
    // No coefficient for neutral BH with two heavy neighbors, or for BH− with three.
    for (String s : new String[] {"B(O)O", "[2H]B(O)O", "[BH-](F)(F)F", "[3H][B-](F)(F)F"}) {
      var m = standard(s);
      var counts = model.getNonPolarAtomTypeCounts(m);
      boolean special = s.startsWith("[2H]") || s.startsWith("[3H]");
      assertEquals(PIN && special ? 0 : 1, counts[21]);
      assertEquals(PIN && special ? 1 : 0, counts[s.contains("F") ? 2 : 0]);
    }
  }

  @Test
  void otherElements() throws Exception {
    for (String[] item :
        new String[][] {
          {"CC", "CC[2H]", "CC[3H]"},
          {"C#C", "[2H]C#C", "[3H]C#C"},
          {"CN", "CN[2H]", "CN[3H]"},
          {"CO", "CO[2H]", "CO[3H]"},
          {"CS", "CS[2H]", "CS[3H]"},
          {"C[PH](=O)C", "CP(=O)(C)[2H]", "CP(=O)(C)[3H]"}
        }) {
      var base = standard(item[0]);
      for (int i = 1; i < 3; i++) {
        var labeled = standard(item[i]);
        assertEquals(base.getAtoms() + 1, labeled.getAtoms());
        assertEquals(model.assessPSA(base), model.assessPSA(labeled));
        assertEquals(
            model.assessNonPolarSurfaceArea(base), model.assessNonPolarSurfaceArea(labeled));
        assertEquals(model.assessPolarSurfaceArea(base), model.assessPolarSurfaceArea(labeled));
      }
    }
  }
}
