import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class SmilesByteTest {
  private static byte[] bytes(String s) {
    return s.getBytes(StandardCharsets.US_ASCII);
  }

  // Use the same initial cursor and one parser per token as SmilesParser.parse.
  private static final class Token extends SmilesAtomParser {
    private final char label;
    private final int next;

    Token(String input, int mode) throws Exception {
      super(new SmilesParser(mode), mode);
      boolean bracket = input.startsWith("[");
      label = input.charAt(bracket ? 1 : 0);
      boolean query = mode != SmilesParser.SMARTS_MODE_IS_SMILES;
      byte[] raw = bytes(input);
      next =
          bracket
              ? parseAtomInsideBrackets(raw, 2, raw.length, query, false)
              : parseAtomOutsideBrackets(raw, 1, raw.length, query);
    }

    int append(StereoMolecule m) throws Exception {
      return addParsedAtom(m, label, next);
    }
  }

  @Test
  void atomTransfer() throws Exception {
    int mode = SmilesParser.SMARTS_MODE_IS_SMILES;
    for (String symbol : List.of("Cl", "Br")) {
      var t = new Token(symbol + "C", mode);
      assertEquals(2, t.next);
      assertEquals(symbol.equals("Cl") ? 17 : 35, t.getAtomicNo());
      assertEquals(-1, t.getExplicitHydrogens());
      assertFalse(t.foundParities());
      assertFalse(t.foundSmartsFeatures());
      assertFalse(t.atomQueryFeaturesFound());
      assertNull(t.getRecursiveGroup());
      var m = new StereoMolecule();
      m.addAtom(6);
      int halogen = t.append(m);
      assertEquals(1, halogen);
      assertEquals(t.getAtomicNo(), m.getAtomicNo(halogen));
    }
    var charged = new Token("[NH3+:17]C", mode);
    var target = new StereoMolecule();
    int n = charged.append(target);
    assertEquals(9, charged.next);
    assertEquals(3, charged.getExplicitHydrogens());
    assertEquals(1, target.getAtomCharge(n));
    assertEquals(17, target.getAtomMapNo(n));
    assertArrayEquals(new byte[] {3}, target.getAtomCustomLabelBytes(n));
    var full = new SmilesParser().parseMolecule("[NH3+:17]C");
    assertEquals(3, full.getAllHydrogens(0));
    assertNull(full.getAtomCustomLabel(0));
    for (String mark : List.of("@", "@@")) {
      var t = new Token("[C" + mark + "H](F)Cl", mode);
      assertTrue(t.foundParities());
      assertEquals(mark.equals("@@"), t.isClockwise());
      assertEquals(1, t.getExplicitHydrogens());
    }
  }

  @Test
  void queryTransfer() throws Exception {
    int mode = SmilesParser.SMARTS_MODE_IS_SMARTS;
    var aromatic = new Token("aO", mode);
    assertTrue(aromatic.atomQueryFeaturesFound());
    assertTrue(aromatic.foundSmartsFeatures());
    var m = new StereoMolecule();
    int a = aromatic.append(m);
    assertTrue(m.isMarkedAtom(a));
    assertTrue((m.getAtomQueryFeatures(a) & Molecule.cAtomQFAny) != 0);
    assertThrows(Exception.class, () -> new Token("[!N,!O]C", mode));
    var negative = new Token("[!N;!O]C", mode);
    assertTrue(negative.foundSmartsFeatures());
    assertTrue(negative.atomQueryFeaturesFound());
    int blocked = negative.append(m);
    assertArrayEquals(new int[] {7, 8}, m.getAtomList(blocked));
    assertTrue((m.getAtomQueryFeatures(blocked) & Molecule.cAtomQFAny) != 0);
    var recursive = new Token("[$(C(=O)O)]N", mode);
    assertTrue(recursive.foundSmartsFeatures());
    assertEquals(11, recursive.next);
    var group = recursive.getRecursiveGroup();
    group.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertTrue(group.isFragment());
    assertEquals(3, group.getAtoms());
    assertEquals(6, group.getAtomicNo(0));
    assertEquals(2, group.getBondOrder(group.getBond(0, 1)));
    assertEquals(1, group.getBondOrder(group.getBond(0, 2)));
    assertThrows(Exception.class, () -> new Token("[$(CO]", mode));
  }

  @Test
  void byteRanges() throws Exception {
    var p = new SmilesParser();
    var m = new StereoMolecule();
    String atom = "N[C@@H:9](F)Cl";
    p.parse(m, bytes(atom));
    String id = m.getIDCode();
    assertEquals(9, m.getAtomMapNo(1));
    byte[] data = bytes("Br." + atom + ".I");
    p.parse(m, data, 3, data.length - 2);
    assertEquals(4, m.getAllAtoms());
    assertEquals(id, m.getIDCode());
    assertEquals(9, m.getAtomMapNo(1));
    p.parse(m, data, 3, data.length - 2, false, false);
    assertEquals(4, m.getAllAtoms());
    assertEquals(9, m.getAtomMapNo(1));
    for (int i = 0; i < 4; i++) assertEquals(0.0, m.getAtomX(i));
    assertNotEquals(id, m.getIDCode());
    p.parse(m, bytes(atom.replace("@@", "@")));
    assertNotEquals(id, m.getIDCode());
    p.parse(m, bytes("CC"));
    assertEquals(2, m.getAllAtoms());
    assertEquals(0, m.getAtomMapNo(1));
  }

  @Test
  void byteReaction() throws Exception {
    int[] count = {-1};
    var parser = new SmilesParser();
    var data = bytes("N->[Cu]>O..Cl>N");
    assertTrue(SmilesParser.isReactionSmiles(data, count));
    assertEquals(2, count[0]);
    var rx = parser.parseReaction(data);
    assertEquals(1, rx.getReactants());
    assertEquals(2, rx.getCatalysts());
    assertEquals(1, rx.getProducts());
    assertEquals(Molecule.cBondTypeMetalLigand, rx.getReactant(0).getBondType(0));
    assertEquals(8, rx.getCatalyst(0).getAtomicNo(0));
    assertEquals(17, rx.getCatalyst(1).getAtomicNo(0));
    assertTrue(SmilesParser.isReactionSmiles(bytes("CC>>C=C"), count));
    assertEquals(0, count[0]);
    for (String invalid : List.of("N->[Cu]", "N>C", "N>>>C")) {
      assertFalse(SmilesParser.isReactionSmiles(bytes(invalid), count));
      assertThrows(Exception.class, () -> parser.parseReaction(bytes(invalid)));
    }
  }

  private static String exocyclicIdentity(String text, int expected) throws Exception {
    var m = new StereoMolecule();
    new SmilesParser().parse(m, text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    int count = 0;
    for (int bond = 0; bond < m.getBonds(); bond++)
      if (m.getBondOrder(bond) == 2) {
        count++;
        assertFalse(m.isRingBond(bond));
        assertEquals(expected, m.getBondCIPParity(bond), text);
      }
    assertEquals(1, count);
    return m.getIDCode();
  }

  @Test
  void exocyclicClosure() throws Exception {
    // F outranks H. The ring carbon followed by N/O/S outranks the path to carbon.
    for (String element : List.of("N", "O", "S"))
      for (int n = 2; n <= 4; n++) {
        var identity = new HashMap<Integer, String>();
        for (String digit : List.of("1", "7", "%11"))
          for (boolean high : new boolean[] {true, false})
            for (String left : List.of("/", "\\"))
              for (String right : List.of("/", "\\")) {
                String longArm = "C".repeat(n);
                String path = high ? "C" + element + longArm : longArm + element + "C";
                String text = "F" + left + "C=C" + digit + right + path + digit;
                boolean opposite = left.equals(right);
                int expected =
                    opposite == high ? Molecule.cBondCIPParityEorP : Molecule.cBondCIPParityZorM;
                String key = exocyclicIdentity(text, expected);
                identity.putIfAbsent(expected, key);
                assertEquals(identity.get(expected), key);
                String output =
                    IsomericSmilesCreator.createSmiles(new SmilesParser().parseMolecule(text));
                // This writer emits the ring from F, with both arms directed.
                // The closing bond points inward, so its slash must agree
                // with the outward slash on the other arm.
                String skeleton = output.replace("/", "").replace("\\", "");
                boolean highFirst = skeleton.equals("FC=C1C" + element + longArm + "1");
                assertTrue(highFirst || skeleton.equals("FC=C1" + longArm + element + "C1"));
                String signs = output.replaceAll("[^/\\\\]", "");
                assertEquals(3, signs.length());
                assertEquals(signs.charAt(1), signs.charAt(2), output);
                assertEquals(
                    expected == Molecule.cBondCIPParityEorP,
                    (signs.charAt(0) == signs.charAt(1)) == highFirst,
                    output);
                assertEquals(key, exocyclicIdentity(output, expected), text);
              }
        assertEquals(2, new HashSet<>(identity.values()).size());
      }
  }

  @Test
  void rangeWarnings() throws Exception {
    int mode = SmilesParser.SMARTS_MODE_IS_SMARTS | SmilesParser.MODE_CREATE_SMARTS_WARNING;
    for (String type : List.of("r", "v"))
      for (int low : new int[] {3, 4})
        for (int high = low; high <= 6; high++) {
          String range = type + "{" + low + "-" + high + "}";
          var parser = new SmilesParser(mode);
          var m = new StereoMolecule();
          parser.parse(m, "[C;" + range + "]");
          String expectedWarning = high == low ? "" : "Unresolved SMARTS features: " + range;
          assertEquals(expectedWarning, parser.getSmartsWarning());
          var single = new StereoMolecule();
          var control = new SmilesParser(mode);
          control.parse(single, "[C;" + type + low + "]");
          assertEquals("", control.getSmartsWarning());
          // Characterization of the lossy fallback. A warning does not imply range support.
          assertEquals(single.getAtomQueryFeatures(0), m.getAtomQueryFeatures(0));
          assertEquals(single.getAtomAbnormalValence(0), m.getAtomAbnormalValence(0));
        }
  }
}
