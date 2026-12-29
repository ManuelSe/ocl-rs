import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionParticipantTest {
  private static final boolean PIN = true;

  // Separate two-atom components. Methanol is oxidised. Methyl halides are unchanged.
  private static StereoMolecule pair(int other, boolean product, int map) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(other);
    m.addBond(0, 1, product && other == 8 ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
    double origin = (product ? 1 : -1) * map * 2;
    m.setAtomX(0, origin);
    m.setAtomX(1, origin + 1.5);
    m.setAtomMapNo(0, map, false);
    m.setAtomMapNo(1, map + 1, false);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static final int[] ELEMENTS = {8, 9, 17, 35};

  private static Reaction row(String reactants, String products, int second) {
    var r = new Reaction();
    for (boolean product : new boolean[] {false, true}) {
      for (char c : (product ? products : reactants).toCharArray()) {
        int i = c - '0';
        StereoMolecule m = pair(i == 1 ? second : ELEMENTS[i], product, 2 * i + 1);
        if (product) r.addProduct(m);
        else r.addReactant(m);
      }
    }
    assertTrue(r.isMapped());
    return r;
  }

  private static void check(StereoMolecule m, int i, boolean product, boolean mapped) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    int carbon = m.getAtomicNo(0) == 6 ? 0 : 1;
    assertEquals(6, m.getAtomicNo(carbon));
    assertEquals(ELEMENTS[i], m.getAtomicNo(1 - carbon));
    assertEquals(product && i == 0 ? 2 : 1, m.getBondOrder(0));
    assertEquals(mapped ? 2 * i + 1 : 0, m.getAtomMapNo(carbon));
    assertEquals(mapped ? 2 * i + 2 : 0, m.getAtomMapNo(1 - carbon));
    // The drawing has a rightward bond, reactants left of zero, products right.
    assertTrue(m.getAtomX(carbon) * (product ? 1 : -1) > 0);
    assertTrue(m.getAtomX(carbon) < m.getAtomX(1 - carbon));
    assertEquals(m.getAtomY(carbon), m.getAtomY(1 - carbon));
  }

  private static boolean sameCoordinates(StereoMolecule a, StereoMolecule b) {
    for (int i = 0; i < 2; i++)
      if (a.getAtomicNo(i) != b.getAtomicNo(i)
          || a.getAtomX(i) != b.getAtomX(i)
          || a.getAtomY(i) != b.getAtomY(i)) return false;
    return true;
  }

  @Test
  void embeddedCoordinates() {
    for (String order : List.of("0", "01", "10")) {
      var rxn = row(order, order, 9);
      var text = encode(rxn, true, INCLUDE_DEFAULT | RETAIN_REACTANT_AND_PRODUCT_ORDER);
      byte[] data = text.getBytes(UTF_8);
      var all = decodeMolecules(data, null, null, true, true);
      var products = decodeMolecules(data, null, null, false, true);
      int n = order.length();
      assertEquals(n * 2, all.length);
      assertEquals(n, products.length);
      for (int i = 0; i < n; i++) {
        int index = order.charAt(i) - '0';
        check(all[i], index, false, false);
        check(all[n + i], index, true, false);
        assertEquals(!PIN, sameCoordinates(all[n + i], products[i]));
        if (!PIN) check(products[i], index, true, false);
      }
    }
  }

  @Test
  void separateChannels() {
    for (String left : List.of("01", "10"))
      for (String right : List.of("01", "10")) {
        var rxn = row(left, right, 9);
        String[] fields = encode(rxn, true, false);
        assertEquals(5, fields.length);
        assertArrayEquals(encode(rxn, true), encode(rxn, true, true));
        String text = encode(rxn, true, INCLUDE_DEFAULT | RETAIN_REACTANT_AND_PRODUCT_ORDER);
        for (int mask = 1; mask <= 3; mask++) {
          boolean reactants = (mask & 1) != 0, products = (mask & 2) != 0;
          for (boolean mapped : new boolean[] {true, false}) {
            var fromText = decodeMolecules(text, true, mapped, reactants, products);
            var split = decodeMolecules(fields[0].getBytes(UTF_8), fields[2].getBytes(UTF_8),
                mapped ? fields[1].getBytes(UTF_8) : null, reactants, products);
            String order = (reactants ? left : "") + (products ? right : "");
            assertEquals(order.length(), split.length);
            assertEquals(order.length(), fromText.length);
            for (int i = 0; i < split.length; i++) {
              boolean product = !reactants || i >= left.length();
              check(split[i], order.charAt(i) - '0', product, mapped);
              check(fromText[i], order.charAt(i) - '0', product, mapped);
              assertTrue(sameCoordinates(split[i], fromText[i]));
            }
          }
        }
        assertTrue(rxn.isMapped());
      }
    assertNull(decodeMolecules(null, true, true, true, true));
    for (String invalid : List.of("", "!", "!x", "x!", "x"))
      assertNull(decodeMolecules(invalid.getBytes(UTF_8), null, null, true, true));
  }

  @Test
  void completeAssignments() {
    int accepted = 0;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) if (i != j)
        for (int k = 0; k < 4; k++) if (i != k && j != k) {
          String order = "" + i + j + k + (6 - i - j - k);
          if (RSSSearcher.match(row("0123", "0123", 9), row("0123", order, 9))) accepted++;
        }
    assertEquals(PIN ? 12 : 24, accepted);
    // Both methanols match the query reactant, but only the second is oxidised.
    var tied = new Reaction();
    tied.addReactant(pair(8, false, 1));
    tied.addReactant(pair(8, false, 3));
    tied.addProduct(pair(8, false, 1));
    tied.addProduct(pair(8, true, 3));
    assertTrue(tied.isMapped());
    assertEquals(!PIN, RSSSearcher.match(row("0", "0", 9), tied));
    for (String target : List.of("01", "10"))
      for (String order : List.of("01", "10")) {
        var q = row(order, order, 7);
        var r = row(target, target, 9);
        assertEquals(PIN && order.equals("01"), RSSSearcher.match(q, r));
        assertFalse(q.isFragment());
        assertTrue(q.isMapped());
        assertTrue(r.isMapped());
      }
  }

  @Test
  void mappedControls() {
    // The key filter is a coordinatewise comparison of nonnegative counts.
    var search = new RSSSearcher();
    assertNotNull(search);
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++)
        for (int c = 0; c < 4; c++)
          for (int d = 0; d < 4; d++)
            assertEquals(c <= a && d <= b, RSSSearcher.matchKeys(
                new byte[] {(byte) a, (byte) b}, new byte[] {(byte) c, (byte) d}));
    assertFalse(RSSSearcher.matchKeys(null, new byte[0]));
    assertFalse(RSSSearcher.matchKeys(new byte[1], null));
    assertFalse(RSSSearcher.matchKeys(new byte[2], new byte[1]));
    for (String a : List.of("01", "10"))
      for (String b : List.of("01", "10")) {
        assertTrue(RSSSearcher.match(row("01", "01", 9), row(a, b, 9)));
        assertTrue(RSSSearcher.match(row("0", "0", 9), row(a, b, 9)));
        assertFalse(RSSSearcher.match(row(a, b, 9), row("0", "0", 9)));
        assertFalse(RSSSearcher.match(row("10", "10", 7), row(a, b, 9)));
      }
  }

  @Test
  void registryGrowth() {
    var r = new DatabaseReaction();
    r.addReactant(pair(8, false, 1));
    r.setMoleculeRegNo(0, 421);
    r.addProduct(pair(8, true, 1));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> r.setMoleculeRegNo(1, 837));
    else r.setMoleculeRegNo(1, 837);
    assertEquals(421, r.getMoleculeRegNo(0));
    assertEquals(PIN ? -1 : 837, r.getMoleculeRegNo(1));

    var db = new DatabaseReaction();
    db.addReactant(pair(8, false, 1));
    db.addProduct(pair(8, true, 1));
    db.setMoleculeRegNo(0, 421);
    db.setMoleculeRegNo(1, 837);
    db.addReactant(pair(9, false, 3), 0);
    db.addProduct(pair(9, true, 3), 0);
    assertEquals(9, db.getMolecule(0).getAtomicNo(1));
    assertEquals(8, db.getMolecule(1).getAtomicNo(1));
    assertEquals(PIN ? 837 : 421, db.getMoleculeRegNo(1));
    assertEquals(PIN ? -1 : 837, db.getMoleculeRegNo(3));
    db.clear();
    assertEquals(0, db.getMolecules());
    db.addReactant(pair(17, false, 5));
    assertEquals(PIN ? 421 : -1, db.getMoleculeRegNo(0));
  }

  @Test
  void fixedRegistry() {
    var r = new DatabaseReaction();
    assertEquals(-1, r.getMoleculeRegNo(0));
    r.addReactant(pair(8, false, 1));
    r.addProduct(pair(8, true, 1));
    r.addCatalyst(pair(9, false, 3));
    assertEquals(2, r.getMolecules());
    r.setReactionRegNo(0x35791);
    r.setMoleculeRegNo(1, 837);
    r.setMoleculeRegNo(0, 421);
    for (int yield : new int[] {-1, 0, 73, 100}) {
      r.setReactionYield(yield);
      assertEquals(yield, r.getReactionYield());
      assertEquals(0x35791, r.getReactionRegNo());
      assertEquals(421, r.getMoleculeRegNo(0));
      assertEquals(837, r.getMoleculeRegNo(1));
      assertEquals(-1, r.getMoleculeRegNo(2));
    }
    r.setMoleculeRegNo(0, 42);
    assertEquals(42, r.getMoleculeRegNo(0));
    assertEquals(837, r.getMoleculeRegNo(1));
  }
}
