import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.IsotopeHelper;
import com.actelion.research.chem.MolecularFormula;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import java.util.*;
import org.junit.jupiter.api.Test;

class FormulaAuditTest {
  // NIST neutral isotope masses and standard atomic weight intervals, see docs/formula-audit.md.
  private static final double H = 1.00782503223, D = 2.01410177812, T = 3.0160492779;
  private static final double C13 = 13.00335483507, N = 14.00307400443;
  private static final double O = 15.99491461957, O18 = 17.99915961286;

  private static StereoMolecule parse(String input, int mode) {
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES | mode).parseMolecule(input);
    assertNotNull(m, input);
    assertFalse(m.isFragment());
    return m;
  }

  private static MolecularFormula formula(String input) {
    return new MolecularFormula(parse(input, 0));
  }

  private static void sameWeights(MolecularFormula a, MolecularFormula b) {
    assertEquals(a.getFormula(), b.getFormula());
    assertEquals(a.getAbsoluteWeight(), b.getAbsoluteWeight());
    assertEquals(a.getRelativeWeight(), b.getRelativeWeight());
  }

  @Test
  void compositionAndCharge() {
    for (String[] pair :
        List.of(
            new String[] {"C", "CH4"},
            new String[] {"c1ccccc1", "C6H6"},
            new String[] {"CCO.O", "C2H8O2"},
            new String[] {"O.O", "H4O2"},
            new String[] {"[NH4+]", "H4N"},
            new String[] {"[OH-]", "HO"},
            new String[] {"[NH4+].[Cl-]", "H4NCl"},
            new String[] {"[Cl-].[Na+]", "ClNa"},
            new String[] {"[Na+].[O-]C(C)=O", "C2H3O2Na"},
            new String[] {"[NH3+]CC(=O)[O-]", "C2H5NO2"})) {
      assertEquals(pair[1], formula(pair[0]).getFormula(), pair[0]);
    }
    sameWeights(formula("NCC(=O)O"), formula("[NH3+]CC(=O)[O-]"));
    sameWeights(formula("[NH4+].[OH-]"), formula("N.O"));
    sameWeights(formula("CCO.O"), formula("O.OCC"));
    var mixture = formula("CCO.O");
    assertEquals(
        formula("CCO").getAbsoluteWeight() + formula("O").getAbsoluteWeight(),
        mixture.getAbsoluteWeight(),
        1e-12);
    assertEquals(
        formula("CCO").getRelativeWeight() + formula("O").getRelativeWeight(),
        mixture.getRelativeWeight(),
        1e-12);
    var empty = new MolecularFormula(new StereoMolecule());
    assertEquals("", empty.getFormula());
    assertEquals(0.0, empty.getAbsoluteWeight());
    assertEquals(0.0, empty.getRelativeWeight());
  }

  @Test
  void explicitHydrogen() {
    for (String[] row :
        List.of(
            new String[] {"O", "[H]O[H]", "2"},
            new String[] {"CCO", "[H]OC([H])([H])C([H])([H])[H]", "6"},
            new String[] {"[NH4+]", "[NH4+]", "4"},
            new String[] {"[2H]O", "[H]O[2H]", "1"})) {
      var m = parse(row[1], SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
      var withH = new MolecularFormula(m);
      assertEquals(Integer.parseInt(row[2]), m.getAllAtoms() - m.getAtoms());
      sameWeights(formula(row[0]), withH);
      m.removeExplicitHydrogens(false);
      assertEquals(m.getAtoms(), m.getAllAtoms());
      sameWeights(withH, new MolecularFormula(m));
    }
    sameWeights(formula("O"), formula("[1H]O[1H]"));
    assertEquals("H2", formula("[H][H]").getFormula());
    assertEquals("D2", formula("[2H][2H]").getFormula());
    assertEquals("HOD", formula("[2H]O").getFormula());
    assertEquals("OD2", formula("[2H]O[2H]").getFormula());
    assertEquals("OT2", formula("[3H]O[3H]").getFormula());
    assertEquals("ODT", formula("[2H]O[3H]").getFormula());
    sameWeights(formula("[2H]O[3H]"), formula("[3H]O[2H]"));
  }

  private static void checkMass(String smiles, int c, int h, int n, int o) {
    var f = formula(smiles);
    double exact = c * 12.0 + h * H + n * N + o * O;
    double lower = c * 12.0096 + h * 1.00784 + n * 14.00643 + o * 15.99903;
    double upper = c * 12.0116 + h * 1.00811 + n * 14.00728 + o * 15.99977;
    double rounding = (c + n + o) * 0.0005 + h * 0.000005;
    assertEquals(exact, f.getAbsoluteWeight(), (h + n + o) * 0.0000005, smiles);
    assertTrue(
        f.getRelativeWeight() >= lower - rounding && f.getRelativeWeight() <= upper + rounding,
        smiles);
    assertNotEquals(f.getAbsoluteWeight(), f.getRelativeWeight());
  }

  @Test
  void referenceWeights() {
    checkMass("C", 1, 4, 0, 0);
    checkMass("O", 0, 2, 0, 1);
    checkMass("CCO", 2, 6, 0, 1);
    checkMass("CC(=O)N", 2, 5, 1, 1);
    checkMass("NCC(=O)O", 2, 5, 1, 2);
    // Formula masses sum neutral atoms, without correcting for missing or excess electrons.
    checkMass("[NH4+]", 0, 4, 1, 0);
    checkMass("[OH-]", 0, 1, 0, 1);
  }

  @Test
  void isotopeIncrements() {
    var methane = formula("C");
    var labelled = formula("[13CH4]");
    assertEquals("CH4", labelled.getFormula());
    assertEquals(C13 - 12, labelled.getAbsoluteWeight() - methane.getAbsoluteWeight(), 5e-8);
    assertEquals(C13 + 4 * H, labelled.getAbsoluteWeight(), 4 * 5e-7 + 5e-8);
    assertEquals(
        C13, labelled.getRelativeWeight() - 2 * formula("[H][H]").getRelativeWeight(), 5e-8);
    var heavyO = formula("[18OH2]");
    assertEquals("H2O", heavyO.getFormula());
    assertEquals(O18 + 2 * H, heavyO.getAbsoluteWeight(), 2 * 5e-7 + 5e-7);
    // The historical 18O value lies outside the half-microdalton reference band.
    double measuredO = heavyO.getRelativeWeight() - formula("[H][H]").getRelativeWeight();
    assertTrue(measuredO - O18 > 5e-7);
    assertEquals(17.999160419, measuredO, 1e-12);
    assertEquals(IsotopeHelper.getAbsoluteMass(8, 18), measuredO, 1e-12);
    var unknown = formula("[99CH4]");
    assertEquals("CH4", unknown.getFormula());
    assertTrue(Double.isNaN(unknown.getAbsoluteWeight()));
    assertTrue(Double.isNaN(unknown.getRelativeWeight()));
  }

  @Test
  void formulaSnapshot() {
    var m = parse("CO", 0);
    var first = new MolecularFormula(m);
    m.setAtomMass(0, 13);
    m.ensureHelperArrays(Molecule.cHelperAll);
    var labelled = new MolecularFormula(m);
    sameWeights(formula("CO"), first);
    sameWeights(formula("[13CH3]O"), labelled);
    assertEquals(C13 - 12, labelled.getAbsoluteWeight() - first.getAbsoluteWeight(), 5e-8);
    m.deleteAtom(1);
    sameWeights(formula("[13CH4]"), new MolecularFormula(m));
    sameWeights(formula("[13CH3]O"), labelled);
    sameWeights(formula("CO"), first);
  }

  @Test
  void hydrogenMassControl() {
    assertEquals(H, formula("[H][H]").getAbsoluteWeight() / 2, 5e-7);
    assertEquals(T, formula("[3H][3H]").getAbsoluteWeight() / 2, 5e-6);
    assertEquals(D, formula("[2H][2H]").getRelativeWeight() / 2, 5e-5);
    assertEquals(T, formula("[3H][3H]").getRelativeWeight() / 2, 5e-5);
    assertEquals(D, IsotopeHelper.getAbsoluteMass(1, 2), 5e-9);
    assertEquals(T, IsotopeHelper.getAbsoluteMass(1, 3), 5e-8);
  }

  @Test
  void deuteriumMass() {
    // formula-002. Isolating the contribution per D removes oxygen rounding from the comparison.
    double measured = formula("[2H][2H]").getAbsoluteWeight() / 2;
    assertEquals(2.0140, measured);
    assertTrue(D - measured > 0.0001);
    double h = formula("[H][H]").getAbsoluteWeight() / 2;
    double water = formula("O").getAbsoluteWeight();
    assertEquals(measured - h, formula("[2H]O").getAbsoluteWeight() - water, 1e-12);
    assertEquals(2 * (measured - h), formula("[2H]O[2H]").getAbsoluteWeight() - water, 1e-12);
    assertEquals(
        measured - h,
        formula("CCO[2H]").getAbsoluteWeight() - formula("CCO").getAbsoluteWeight(),
        1e-12);
  }

  @Test
  void equalityControl() {
    var a = formula("CCO");
    var b = formula("COC");
    var c = formula("OCC");
    assertTrue(a.equals(a));
    assertTrue(a.equals(b) && b.equals(a));
    assertTrue(b.equals(c) && a.equals(c));
    assertFalse(a.equals(null));
    assertFalse(a.equals("C2H6O"));
    assertFalse(a.equals(formula("CCCO")));
    assertTrue(a.equals(formula("[13CH3]CO")));
    assertNotEquals(a.getAbsoluteWeight(), formula("[13CH3]CO").getAbsoluteWeight());
  }

  @Test
  void formulaEquality() throws Exception {
    var water = formula("O");
    var sulfide = formula("S");
    var methane = formula("C");
    var methanol = formula("CO");
    var empty = new MolecularFormula(new StereoMolecule());
    assertEquals("H2O", water.getFormula());
    assertEquals("H2S", sulfide.getFormula());
    assertEquals("CH4", methane.getFormula());
    assertEquals("CH4O", methanol.getFormula());
    // formula-001. Counts alone also conflate different elements and matching prefixes.
    assertTrue(water.equals(sulfide));
    assertTrue(sulfide.equals(water));
    assertTrue(formula("[2H][2H]").equals(formula("[H][H]")));
    assertTrue(methane.equals(methanol));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> methanol.equals(methane));
    assertTrue(empty.equals(water));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> water.equals(empty));
    assertEquals(Object.class, MolecularFormula.class.getMethod("hashCode").getDeclaringClass());
  }
}
