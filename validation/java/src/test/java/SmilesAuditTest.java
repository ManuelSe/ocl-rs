import static com.actelion.research.chem.IsomericSmilesCreator.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SmilesAuditTest {
  private static StereoMolecule parse(String text, boolean query) {
    int mode = query ? SmilesParser.SMARTS_MODE_IS_SMARTS : SmilesParser.SMARTS_MODE_IS_SMILES;
    var m = new SmilesParser(mode | SmilesParser.MODE_NO_STACKTRACES).parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(query, m.isFragment(), text);
    return m;
  }

  private static String encode(StereoMolecule m, int mode) {
    return new IsomericSmilesCreator(m, mode).getSmiles();
  }

  private static boolean match(StereoMolecule q, String s) {
    var search = new SSSearcher();
    search.setMol(q, parse(s, false));
    return search.isFragmentInMolecule();
  }

  private static int index(StereoMolecule m, int map) {
    int found = -1;
    for (int i = 0; i < m.getAllAtoms(); i++)
      if (m.getAtomMapNo(i) == map) {
        assertEquals(-1, found, "duplicate map " + map);
        found = i;
      }
    assertNotEquals(-1, found, "missing map " + map);
    return found;
  }

  private static void aminoAcid(StereoMolecule m, int parity, boolean labelMethyl) {
    assertEquals(6, m.getAllAtoms());
    assertEquals(5, m.getAllBonds());
    // map, element, mass, charge, implicit H
    for (int[] row :
        new int[][] {
          {11, 7, 0, 1, 3},
          {31, 6, 0, 0, 1},
          {42, 6, labelMethyl ? 13 : 0, 0, 3},
          {73, 6, labelMethyl ? 0 : 13, 0, 0},
          {17, 8, 0, 0, 0},
          {5, 8, 0, -1, 0}
        }) {
      int a = index(m, row[0]);
      assertEquals(row[1], m.getAtomicNo(a));
      assertEquals(row[2], m.getAtomMass(a));
      assertEquals(row[3], m.getAtomCharge(a));
      assertEquals(row[4], m.getImplicitHydrogens(a));
    }
    for (int[] edge :
        new int[][] {{11, 31, 1}, {31, 42, 1}, {31, 73, 1}, {73, 17, 2}, {73, 5, 1}}) {
      int b = m.getBond(index(m, edge[0]), index(m, edge[1]));
      assertTrue(b >= 0);
      assertEquals(edge[2], m.getBondOrder(b));
    }
    assertEquals(parity, m.getAtomCIPParity(index(m, 31)));
  }

  @Test
  void mappedAlanine() {
    Set<String> ids = new HashSet<>();
    for (boolean methyl : new boolean[] {false, true})
      for (String marker : List.of("@@", "@")) {
        // OCL compares immediate carbon masses before expanding the ligand shells.
        int parity = marker.equals("@@") != methyl ? cAtomCIPParitySorP : cAtomCIPParityRorM;
        String tail = methyl ? "([13CH3:42])[C:73]" : "([CH3:42])[13C:73]";
        var m = parse("[NH3+:11][C" + marker + "H:31]" + tail + "(=[O:17])[O-:5]", false);
        aminoAcid(m, parity, methyl);
        String id = m.getIDCode();
        ids.add(id);
        String encoded = encode(m, MODE_INCLUDE_MAPPING);
        var round = parse(encoded, false);
        aminoAcid(round, parity, methyl);
        assertEquals(id, round.getIDCode());
        m.swapAtoms(0, 4);
        m.ensureHelperArrays(cHelperCIP);
        aminoAcid(m, parity, methyl);
        assertEquals(encoded, encode(m, MODE_INCLUDE_MAPPING));
        var plain = parse(createSmiles(m), false);
        assertEquals(id, plain.getIDCode());
        for (int i = 0; i < plain.getAllAtoms(); i++) assertEquals(0, plain.getAtomMapNo(i));
      }
    assertEquals(4, ids.size());
  }

  @Test
  void mappedAlkene() {
    Set<String> ids = new HashSet<>();
    for (String slash : List.of("/", "\\")) {
      var source = parse("[F:15]/[CH:3]=[CH:9]" + slash + "[Cl:4]", false);
      for (var m : List.of(source, parse(encode(source, MODE_INCLUDE_MAPPING), false))) {
        ids.add(m.getIDCode());
        assertEquals(source.getIDCode(), m.getIDCode());
        int bond = m.getBond(index(m, 3), index(m, 9));
        assertEquals(2, m.getBondOrder(bond));
        assertEquals(
            slash.equals("/") ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(bond));
        assertEquals(9, m.getAtomicNo(index(m, 15)));
        assertEquals(17, m.getAtomicNo(index(m, 4)));
      }
    }
    assertEquals(2, ids.size());
  }

  @Test
  void aromaticAndSalt() {
    for (String s :
        List.of(
            "CC(=O)Oc1ccccc1C(=O)O", "c1cc[nH]c1", "c1ccc2ccccc2c1", "[Na+].O=C([O-])c1ccccc1")) {
      var m = parse(s, false);
      String aromatic = createSmiles(m);
      String kekule = encode(m, MODE_KEKULIZED_OUTPUT);
      assertTrue(aromatic.contains("c"));
      assertFalse(kekule.contains("c"));
      assertTrue(kekule.contains("="));
      for (String written : List.of(aromatic, kekule)) {
        var d = parse(written, false);
        assertEquals(m.getIDCode(), d.getIDCode(), s);
        assertEquals(m.getAllAtoms(), d.getAllAtoms());
        assertEquals(m.getAllBonds(), d.getAllBonds());
        String replay = createSmiles(d);
        if (s.equals("c1ccc2ccccc2c1") && written.equals(kekule)) {
          // The traversal distinguishes Kekulé assignments. Test the pinned spellings separately.
          assertEquals("c1ccc(cccc2)c2c1", aromatic);
          assertEquals("c1cc2ccccc2cc1", replay);
          assertEquals(d.getIDCode(), parse(replay, false).getIDCode());
        } else assertEquals(aromatic, replay);
      }
    }
    assertEquals("", createSmiles(new StereoMolecule()));
    assertEquals("", createSmiles(null));
    var parser = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    for (String bad : List.of("C1CC", "[13CH3", "CC)")) assertNull(parser.parseMolecule(bad), bad);
    assertEquals("CC", createSmiles(parser.parseMolecule("C(C")));
    assertNotNull(parser.parseMolecule("C1CC1"));
  }

  @Test
  void atomListControl() {
    for (String s : List.of("[#7,#8]", "[N,O]")) {
      var m = parse(s, true);
      for (var q : List.of(m, parse(createSmarts(m), true))) {
        assertArrayEquals(new int[] {7, 8}, q.getAtomList(0));
        assertTrue(match(q, "N"));
        assertTrue(match(q, "O"));
        assertFalse(match(q, "C"));
      }
    }
    var negative = parse("[!#7;!#8]", true);
    assertTrue(match(negative, "C"));
    assertFalse(match(negative, "N"));
    assertFalse(match(negative, "O"));
    var wildcard = parse(createSmarts(parse("*", true)), true);
    assertTrue(match(wildcard, "C"));
    assertTrue(match(wildcard, "O"));
  }

  @Test
  void excludedElements() {
    // smiles-001. Membership must be negated for every element.
    for (int mode : new int[] {MODE_CREATE_SMARTS, MODE_CREATE_SMARTS | MODE_INCLUDE_MAPPING}) {
      var source = parse("[!#7;!#8:11]", true);
      var q = parse(encode(source, mode), true);
      assertArrayEquals(new int[] {7, 8}, q.getAtomList(0));
      assertEquals(mode == MODE_CREATE_SMARTS ? 0 : 11, q.getAtomMapNo(0));
      assertEquals(0, q.getAtomQueryFeatures(0) & cAtomQFAny);
      assertFalse(match(q, "C"));
      assertTrue(match(q, "N"));
      assertTrue(match(q, "O"));
      var single = parse(encode(parse("[!#6]", true), mode), true);
      assertTrue(match(single, "C"));
      assertFalse(match(single, "O"));
      var h = parse(encode(parse("[!#7;!#8;H2]", true), mode), true);
      assertFalse(match(h, "C=C"));
      assertTrue(match(h, "O"));
      assertFalse(match(h, "CC"));
    }
  }

  private static final String ORDER = "[C:5]-,=[O:7]";
  private static final String RING = "[C:5]@[C:7]";
  private static final String CHAIN = "[C:5]!@[C:7]";

  @Test
  void bondControl() {
    var order = parse(createSmarts(parse(ORDER, true)), true);
    assertTrue(match(order, "CO"));
    assertTrue(match(order, "C=O"));
    assertFalse(match(order, "CC"));
    var ring = parse(createSmarts(parse(RING, true)), true);
    assertTrue(match(ring, "C1CC1"));
    assertFalse(match(ring, "CC"));
    var chain = parse(createSmarts(parse(CHAIN, true)), true);
    assertFalse(match(chain, "C1CC1"));
    assertTrue(match(chain, "CC"));
  }

  private static StereoMolecule mappedQuery(String text, int mode) {
    var q = parse(encode(parse(text, true), mode), true);
    assertEquals(2, q.getAllAtoms());
    assertEquals(6, q.getAtomicNo(index(q, 5)));
    assertEquals(text.equals(ORDER) ? 8 : 6, q.getAtomicNo(index(q, 7)));
    return q;
  }

  @Test
  void combinedBondModes() {
    // smiles-002. Optional output flags must preserve bond predicates.
    for (int extra :
        new int[] {MODE_INCLUDE_MAPPING, MODE_INCLUDE_MAPPING | MODE_KEKULIZED_OUTPUT}) {
      int mode = MODE_CREATE_SMARTS | extra;
      var order = mappedQuery(ORDER, mode);
      assertTrue(match(order, "CO"));
      assertFalse(match(order, "C=O"));
      assertFalse(match(order, "CC"));
      var ring = mappedQuery(RING, mode);
      assertTrue(match(ring, "C1CC1"));
      assertTrue(match(ring, "CC"));
      var chain = mappedQuery(CHAIN, mode);
      assertTrue(match(chain, "C1CC1"));
      assertTrue(match(chain, "CC"));
    }
  }

  private static StereoMolecule chargeQuery(int sign) {
    var m = new StereoMolecule();
    m.addAtom(7);
    m.setAtomMapNo(0, 42, false);
    long allowed =
        sign < 0 ? cAtomQFNotChargeNeg : sign > 0 ? cAtomQFNotChargePos : cAtomQFNotCharge0;
    m.setAtomQueryFeature(0, cAtomQFCharge & ~allowed, true);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void chargeControl() {
    var neutral = parse(createSmarts(chargeQuery(0)), true);
    assertTrue(match(neutral, "N"));
    assertFalse(match(neutral, "[NH4+]"));
    assertFalse(match(neutral, "[NH2-]"));
    for (String text : List.of("[N+]", "[N-]", "[Mg+2]", "[O-2]")) {
      var q = parse(text, true);
      assertEquals(q.getAtomCharge(0), parse(createSmarts(q), true).getAtomCharge(0));
    }
  }

  @Test
  void chargeSigns() {
    // smiles-003. The writer approximates each sign query by a unit charge.
    for (int sign : new int[] {-1, 1}) {
      String target = sign < 0 ? "[NH2-]" : "[NH4+]";
      var source = chargeQuery(sign);
      assertEquals(0, source.getAtomCharge(0));
      assertTrue(match(source, target));
      assertFalse(match(source, "N"));
      for (int extra : new int[] {0, MODE_INCLUDE_MAPPING}) {
        var q = parse(encode(source, MODE_CREATE_SMARTS | extra), true);
        assertEquals(extra == 0 ? 0 : 42, q.getAtomMapNo(0));
        assertEquals(2 * sign, q.getAtomCharge(0));
        assertFalse(match(q, target));
        assertFalse(match(q, "N"));
      }
    }
  }

  @Test
  void amideSelectivity() {
    // Primary, secondary and tertiary amides differ at the nitrogen.
    for (int h = 0; h <= 2; h++) {
      var source = parse("[C:17](=[O:42])[N;H" + h + ":5]", true);
      for (int mode : new int[] {MODE_CREATE_SMARTS, MODE_CREATE_SMARTS | MODE_INCLUDE_MAPPING}) {
        var q = parse(encode(source, mode), true);
        if ((mode & MODE_INCLUDE_MAPPING) != 0) {
          assertEquals(6, q.getAtomicNo(index(q, 17)));
          assertEquals(8, q.getAtomicNo(index(q, 42)));
          assertEquals(7, q.getAtomicNo(index(q, 5)));
        }
        for (var test : List.of(source, q)) {
          assertEquals(h == 2, match(test, "CC(=O)N"));
          assertEquals(h == 1, match(test, "CC(=O)NC"));
          assertEquals(h == 0, match(test, "CC(=O)N(C)C"));
          assertFalse(match(test, "CC(=O)OC"));
          assertFalse(match(test, "CCN"));
        }
      }
    }
  }

  @Test
  void arylComposition() {
    // All listed structures contain only implicit hydrogens.
    Map<String, int[]> counts =
        Map.of(
            "CC(=O)Oc1ccccc1C(=O)O", new int[] {13, 13, 8, 6, 0},
            "c1cc[nH]c1", new int[] {5, 5, 5, 5, 0},
            "c1ccc2ccccc2c1", new int[] {10, 11, 8, 11, 0},
            "[Na+].O=C([O-])c1ccccc1", new int[] {10, 9, 5, 6, 2});
    for (var row : counts.entrySet()) {
      var m = parse(row.getKey(), false);
      for (String s : List.of(row.getKey(), createSmiles(m), encode(m, MODE_KEKULIZED_OUTPUT))) {
        var d = parse(s, false);
        int charged = 0, total = 0, aromatic = 0;
        for (int i = 0; i < d.getAllAtoms(); i++) {
          int charge = d.getAtomCharge(i);
          if (charge != 0) charged++;
          total += charge;
        }
        for (int i = 0; i < d.getBonds(); i++) if (d.isAromaticBond(i)) aromatic++;
        assertArrayEquals(
            row.getValue(),
            new int[] {
              d.getAllAtoms(), d.getAllBonds(), d.getImplicitHydrogens(), aromatic, charged
            },
            s);
        assertEquals(0, total);
      }
    }
  }
}
