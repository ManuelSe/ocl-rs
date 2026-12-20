import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.MoleculeNeutralizer.neutralizeChargedMolecule;
import static com.actelion.research.chem.MoleculeStandardizer.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.DockingUtils;
import java.util.*;
import org.junit.jupiter.api.Test;

class StandardizationAuditTest {
  private static final String BETAINE_ACID = "C[N+](C)(C)CC(=O)O";
  private static final String AZIDE = "[N-]=[N+]=[N-]";
  private static final String TMA = "C[N+](C)(C)C";

  private static int charge(StereoMolecule m) {
    int sum = 0;
    for (int i = 0; i < m.getAllAtoms(); i++) sum += m.getAtomCharge(i);
    return sum;
  }

  private static int hydrogenCount(StereoMolecule m) {
    m.ensureHelperArrays(cHelperNeighbours);
    int sum = 0;
    for (int i = 0; i < m.getAllAtoms(); i++)
      sum += m.getAtomicNo(i) == 1 ? 1 : m.getImplicitHydrogens(i);
    return sum;
  }

  private static void charges(StereoMolecule m, int... expected) {
    assertEquals(expected.length, m.getAllAtoms());
    for (int i = 0; i < expected.length; i++)
      assertEquals(expected[i], m.getAtomCharge(i), "atom " + i);
  }

  // Capture labelled heavy vertices and every heavy edge, ignoring only hydrogen and charge.
  private static List<String> skeleton(StereoMolecule m) {
    m.ensureHelperArrays(cHelperNeighbours);
    var graph = new ArrayList<String>();
    for (int i = 0; i < m.getAtoms(); i++) {
      graph.add(i + "/" + m.getAtomicNo(i) + "/" + m.getAtomMass(i) + "/" + m.getAtomMapNo(i));
      for (int j = 0; j < i; j++) {
        int bond = m.getBond(i, j);
        if (bond >= 0) graph.add(i + "-" + j + "/" + m.getBondOrder(bond));
      }
    }
    return graph;
  }

  private static StereoMolecule standard(String text, int mode) throws Exception {
    var m = Runner.parse(text);
    standardize(m, mode);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  @Test void chargeModes() throws Exception {
    var m = Runner.parse("[NH3+]CC(=O)[O-]");
    var before = skeleton(m);
    assertEquals(0, m.canonizeCharge(false));
    charges(m, 0,0,0,0,0);
    assertEquals(5, hydrogenCount(m));
    assertEquals(before, skeleton(m));
    for (String text : List.of("CC(=O)[O-]", "C[NH2+]C")) {
      var ion = Runner.parse(text);
      int sign = text.contains("-") ? -1 : 1;
      var graph = skeleton(ion);
      int h = hydrogenCount(ion);
      assertEquals(sign, ion.canonizeCharge(true));
      assertEquals(sign, charge(ion));
      assertEquals(h, hydrogenCount(ion));
      assertThrows(Exception.class, () -> ion.canonizeCharge(false));
      assertEquals(0, ion.canonizeCharge(true, true));
      assertEquals(0, charge(ion));
      assertEquals(h - sign, hydrogenCount(ion));
      assertEquals(graph, skeleton(ion));
    }
    assertEquals(0, charge(standard(BETAINE_ACID, MODE_PROHIBIT_REMAINING_CHARGE)));
    assertEquals(1, charge(standard(TMA, MODE_STANDARDIZE_ONLY)));
    var failure = assertThrows(Exception.class, () -> standard(TMA, MODE_PROHIBIT_REMAINING_CHARGE));
    assertEquals("Couldn't neutralize molecule.", failure.getMessage());
  }

  @Test void saltsAndCovalentBonds() throws Exception {
    // The parser can already separate metals, so build actual single bonds explicitly.
    for (int z : new int[]{3,11,19,12,20}) {
      int valence = z == 12 || z == 20 ? 2 : 1;
      var m = new StereoMolecule();
      m.addAtom(z);
      for (int i = 0; i < valence; i++) {
        int o = m.addAtom(8);
        m.addBond(0, o, cBondTypeSingle);
        m.addBond(o, m.addAtom(6), cBondTypeSingle);
      }
      assertEquals(2 * valence, m.getAllBonds());
      standardize(m, MODE_STANDARDIZE_ONLY);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(valence, m.getAtomCharge(0));
      assertEquals(0, m.getConnAtoms(0));
      assertEquals(0, charge(m));
      assertEquals(valence, m.getAllBonds());
      for (int i = 1; i < m.getAtoms(); i += 2) {
        assertEquals(-1, m.getAtomCharge(i));
        assertEquals(1, m.getBondOrder(m.getBond(i, i+1)));
      }
    }
    for (String x : List.of("F","Cl","Br","I")) {
      var m = Runner.parse("CC" + x);
      var graph = skeleton(m);
      m.setAtomCharge(2, -1);
      standardize(m, MODE_STANDARDIZE_ONLY);
      charges(m, 0,0,0);
      assertEquals(graph, skeleton(m));
      charges(standard(TMA + ".[" + x + "-]", MODE_STANDARDIZE_ONLY), 0,1,0,0,0,-1);
    }
    charges(standard("[Na+].[O-]C(=O)C", MODE_STANDARDIZE_ONLY), 1,-1,0,0,0);
    charges(standard("[Na+].[O-]C(=O)C", MODE_LARGEST_FRAGMENT), 0,0,0,0);
  }

  @Test void addedCounterions() throws Exception {
    for (String text : List.of(TMA, "C[N+](C)(C)CC[N+](C)(C)C",
                               "[B-](F)(F)(F)F", "[B-](F)(F)(F)F.[B-](F)(F)(F)F")) {
      var m = Runner.parse(text);
      int q = charge(m), n = m.getAllAtoms(), b = m.getAllBonds();
      assertEquals(text.contains("B") ? (text.contains(".") ? -2 : -1) : (text.equals(TMA) ? 1 : 2), q);
      standardize(m, MODE_ADD_NA_AND_CL | MODE_PROHIBIT_REMAINING_CHARGE);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(0, charge(m));
      assertEquals(n + Math.abs(q), m.getAllAtoms());
      assertEquals(b, m.getAllBonds());
      for (int i = n; i < m.getAllAtoms(); i++) {
        assertEquals(0, m.getConnAtoms(i));
        assertEquals(q < 0 ? 11 : 17, m.getAtomicNo(i));
        assertEquals(-Integer.signum(q), m.getAtomCharge(i));
      }
    }
  }

  @Test void parentFlags() throws Exception {
    String text = "[13CH3][C@H](O)C(=O)O.[Na+]";
    for (int mode : new int[]{MODE_STANDARDIZE_ONLY, MODE_LARGEST_FRAGMENT,
                              MODE_REMOVE_ISOTOPS, MODE_GET_PARENT}) {
      boolean parent = (mode & MODE_LARGEST_FRAGMENT) != 0;
      boolean remove = (mode & MODE_REMOVE_ISOTOPS) != 0;
      var m = standard(text, mode);
      assertEquals(parent ? 6 : 7, m.getAllAtoms());
      assertEquals(remove ? 0 : 13, m.getAtomMass(0));
      assertEquals(parent ? 0 : -1, m.getAtomCharge(5));
      assertEquals(0, charge(m));
      if (parent) {
        String prefix = remove ? "C" : "[13CH3]";
        assertEquals(Runner.parse(prefix + "[C@H](O)C(=O)O").getIDCode(), m.getIDCode());
        assertNotEquals(Runner.parse(prefix + "[C@@H](O)C(=O)O").getIDCode(), m.getIDCode());
      }
      var c = new Canonizer(Runner.parse(text));
      var decoded = getStandardized(c.getIDCode(), c.getEncodedCoordinates(), mode);
      assertEquals(m.getIDCode(), decoded.getIDCode());
    }
  }

  @Test void groupNormalization() throws Exception {
    var amide = standard("CC(O)=NC", MODE_STANDARDIZE_ONLY);
    assertEquals(2, amide.getBondOrder(amide.getBond(1, 2)));
    assertEquals(1, amide.getBondOrder(amide.getBond(1, 3)));
    assertEquals(7, hydrogenCount(amide));
    var ring = standard("OC1=NCCC1", MODE_STANDARDIZE_ONLY);
    assertEquals(1, ring.getBondOrder(ring.getBond(0, 1)));
    assertEquals(2, ring.getBondOrder(ring.getBond(1, 2)));
    var iso = Runner.parse("C[N+]#[C-]");
    iso.setAtomCharge(1, 0);
    iso.setAtomCharge(2, 0);
    standardize(iso, MODE_STANDARDIZE_ONLY);
    charges(iso, 0,1,-1);
    assertEquals(3, iso.getBondOrder(1));
    charges(standard("CC#N", MODE_STANDARDIZE_ONLY), 0,0,0);
    var oxide = standard("C[S+]([O-])C", MODE_STANDARDIZE_ONLY);
    charges(oxide, 0,0,0,0);
    assertEquals(2, oxide.getBondOrder(oxide.getBond(1, 2)));
    charges(standard("C[N+](=O)[O-]", MODE_STANDARDIZE_ONLY), 0,1,0,-1);
    var ammonium = Runner.parse(TMA);
    ammonium.setAtomCharge(1, 0);
    standardize(ammonium, MODE_STANDARDIZE_ONLY);
    charges(ammonium, 0,1,0,0,0);
  }

  record Site(String smiles, int positive, int negative, int hydrogens) {}

  @Test void dockingProtonation() throws Exception {
    for (var site : List.of(new Site("NCC(=O)O", 0,4,5),
                            new Site("NC(CO)C(=O)O", 0,6,7),
                            new Site("CC(=O)Oc1ccccc1C(=O)O", -1,12,7),
                            new Site("CCN(CC)CC(=O)Nc1c(C)cccc1C", 2,-1,23),
                            new Site("CC(=O)Nc1ccc(O)cc1", -1,-1,9))) {
      var m = standard(site.smiles, MODE_STANDARDIZE_ONLY);
      var graph = skeleton(m);
      int heavy = m.getAtoms();
      for (int i = 0; i < heavy; i++) {
        assertEquals(0, m.getAtomCharge(i));
        assertEquals(i == site.negative, AtomFunctionAnalyzer.isAcidicOxygen(m, i));
        assertEquals(i == site.positive, AtomFunctionAnalyzer.isBasicNitrogen(m, i));
      }
      DockingUtils.assignLikelyProtonationStates(m);
      assertEquals(graph, skeleton(m));
      assertEquals(site.hydrogens, hydrogenCount(m));
      assertEquals(heavy + site.hydrogens, m.getAllAtoms());
      for (int i = 0; i < heavy; i++)
        assertEquals(i == site.negative ? -1 : i == site.positive ? 1 : 0, m.getAtomCharge(i));
    }
  }

  @Test void chargeSumControls() {
    for (String text : List.of("[CH2-][N+](=O)[O-]", "C[N+](=O)[O-]", "[O-][N+](=O)[O-]",
                               TMA, TMA + ".[Cl-]", "[B-](F)(F)(F)F")) {
      var m = Runner.parse(text);
      var graph = skeleton(m);
      int expected = text.equals(TMA) ? 1 : text.startsWith("[B") ? -1 : 0;
      assertEquals(expected, neutralizeChargedMolecule(m));
      assertEquals(expected, charge(m));
      assertEquals(graph, skeleton(m));
    }
  }

  @Test void chargedFragmentOrder() {
    for (int helper : new int[]{cHelperRings, cHelperAll}) {
      var m = Runner.parse("[O-][N+](=O)[CH2-]");
      m.ensureHelperArrays(helper);
      var graph = skeleton(m);
      assertEquals(-1, charge(m));
      int reported = neutralizeChargedMolecule(m);
      charges(m, -1,1,0,0);
      assertEquals(0, charge(m));
      assertEquals(3, hydrogenCount(m));
      assertEquals(graph, skeleton(m));
      assertEquals(1, reported); // standardization-001
      var mixture = Runner.parse("[O-][N+](=O)[CH2-].CC(=O)O");
      assertEquals(0, neutralizeChargedMolecule(mixture));
      assertEquals(-1, charge(mixture)); // standardization-001
    }
  }

  @Test void azideControls() throws Exception {
    charges(standard(AZIDE + ".[Na+]", MODE_PROHIBIT_REMAINING_CHARGE), -1,1,-1,1);
    charges(standard("CN=[N+]=[N-]", MODE_PROHIBIT_REMAINING_CHARGE), 0,0,1,-1);
    charges(standard("CN.[B-](F)(F)(F)F", MODE_PROHIBIT_REMAINING_CHARGE), 0,1,-1,0,0,0,0);
    var m = Runner.parse(AZIDE);
    assertEquals(-1, m.canonizeCharge(true, true));
    charges(m, -1,1,-1);
    assertEquals(0, hydrogenCount(m));
  }

  @Test void strictAzide() throws Exception {
    for (int mode : new int[]{MODE_STANDARDIZE_ONLY, MODE_PROHIBIT_REMAINING_CHARGE,
                              MODE_PROHIBIT_REMAINING_CHARGE | MODE_ADD_NA_AND_CL}) {
      var m = Runner.parse(AZIDE);
      var graph = skeleton(m);
      assertEquals(-1, charge(m));
      assertEquals(0, hydrogenCount(m));
      standardize(m, mode);
      assertEquals(graph, skeleton(m));
      charges(m, 1,1,-1); // standardization-002
      assertEquals(1, charge(m)); // standardization-002
      assertEquals(2, hydrogenCount(m)); // standardization-002
    }
  }

  private static StereoMolecule explicit(String text) {
    var m = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule(text);
    assertNotNull(m);
    m.ensureHelperArrays(cHelperAll);
    return m;
  }

  @Test void acidControls() throws Exception {
    var m = standard(BETAINE_ACID, MODE_PROHIBIT_REMAINING_CHARGE);
    assertEquals(-1, m.getAtomCharge(7));
    assertEquals(1, m.getOccupiedValence(7));
    assertEquals(11, hydrogenCount(m));
    var acid = explicit("CC(=O)O[H]");
    standardize(acid, MODE_STANDARDIZE_ONLY);
    assertEquals(5, acid.getAllAtoms());
    assertEquals(4, hydrogenCount(acid));
    var labelled = explicit(BETAINE_ACID + "[2H]");
    standardize(labelled, MODE_STANDARDIZE_ONLY);
    assertEquals(2, labelled.getAtomMass(8));
    assertEquals(1, charge(labelled));
    assertEquals(0, labelled.getAtomCharge(7));
  }

  @Test void explicitAcidProton() throws Exception {
    for (String text : List.of(BETAINE_ACID + "[H]", BETAINE_ACID + "[H].CO[H]")) {
      var m = explicit(text);
      assertEquals(1, charge(m));
      assertEquals(1, m.getExplicitHydrogens(7));
      int h = hydrogenCount(m);
      var graph = skeleton(m);
      standardize(m, MODE_PROHIBIT_REMAINING_CHARGE);
      assertEquals(graph, skeleton(m));
      assertEquals(0, charge(m));
      assertEquals(-1, m.getAtomCharge(7));
      assertEquals(2, m.getOccupiedValence(7)); // standardization-003
      assertEquals(1, m.getExplicitHydrogens(7)); // standardization-003
      assertEquals(h, hydrogenCount(m)); // standardization-003
      if (text.contains(".")) {
        int alcohol = m.getAtomicNo(8) == 8 ? 8 : 9;
        assertEquals(8, m.getAtomicNo(alcohol));
        assertEquals(1, m.getExplicitHydrogens(alcohol));
      }
    }
  }
}
