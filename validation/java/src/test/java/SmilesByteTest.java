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
}
