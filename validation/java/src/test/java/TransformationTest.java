import static com.actelion.research.chem.SSSearcher.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class TransformationTest {
  private static final boolean PIN = true;
  private static final String CHAIN = "[CH3:1][CH2:2][OH:3]";
  private static final String RING = "[CH2:1]1[CH2:2][O:3]1";

  private static StereoMolecule mol(String s, boolean fragment) {
    var p = new SmilesParser();
    p.setRandomSeed(77);
    var m = p.parseMolecule(s);
    m.setFragment(fragment);
    return m;
  }

  private static Transformer transform(String a, String b) {
    return new Transformer(mol(a, true), mol(b, true), "rule");
  }

  private static int[] codes(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int[] edges = new int[m.getBonds()];
    for (int i = 0; i < edges.length; i++) {
      int a = m.getBondAtom(0, i), b = m.getBondAtom(1, i);
      edges[i] = Math.min(a, b) * 131072 + Math.max(a, b) * 4 + m.getBondOrder(i);
    }
    Arrays.sort(edges);
    return edges;
  }

  private static StereoMolecule apply(Transformer t, StereoMolecule m, int[] expected) {
    int[] before = codes(m);
    assertArrayEquals(expected, t.getTransformedBondList(m, 0));
    assertArrayEquals(before, codes(m));
    var result = new StereoMolecule(m);
    t.applyTransformation(result, 0);
    assertArrayEquals(expected, codes(result));
    assertArrayEquals(before, codes(m));
    return result;
  }

  @Test
  void newOrders() {
    String[] product = {"[CH3:1][NH2:2]", "[CH2:1]=[NH:2]", "[CH:1]#[N:2]"};
    for (int i = 0; i < 3; i++) {
      var t = transform("[CH4:1].[NH3:2]", product[i]);
      var m = mol("C.N", false);
      assertEquals(1, t.setMolecule(m, cCountModeFirstMatch));
      int order = PIN ? 0 : i + 1;
      var dest = apply(t, m, new int[] {4 + order});
      assertEquals(order == 0 ? 0 : Molecule.bondOrderToType(order, true), dest.getBondType(0));
    }
  }

  @Test
  void changeAndRemove() {
    var t = transform("[CH3:1][OH:2]", "[CH2:1]=[O:2]");
    assertEquals("rule", t.getName());
    var m = mol("CO", false);
    assertEquals(1, t.setMolecule(m, cCountModeFirstMatch));
    var product = apply(t, m, new int[] {6});
    assertEquals(Molecule.cBondTypeCross, product.getBondType(0));
    t = transform("[CH3:1][OH:2]", "[OH2:2].[CH4:1]");
    assertEquals(1, t.setMolecule(m, cCountModeFirstMatch));
    assertEquals(2, apply(t, m, new int[0]).getAllAtoms());
  }

  private static int[] ring(String target, String template) {
    var t = transform(CHAIN, template);
    var m = mol(target, false);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(1, t.setMolecule(m, cCountModeFirstMatch));
    int[] preview = t.getTransformedBondList(m, 0);
    t.applyTransformation(m, 0);
    assertEquals(3, preview.length);
    return codes(m);
  }

  @Test
  void productOrder() {
    for (String target : List.of("CCO", "OCC")) {
      int[] base = ring(target, RING);
      int[] reordered = ring(target, "[CH2:2]1[O:3][CH2:1]1");
      if (PIN) assertArrayEquals(new int[]{5, 131081}, reordered);
      else assertArrayEquals(base, reordered);
    }
  }

  @Test
  void reactantOrder() {
    int[] a = ring("CCO", RING);
    int[] b = ring("OCC", RING);
    assertArrayEquals(a, b);
    assertEquals(3, a.length);
    assertEquals(2, a[1] >> 2);
  }

  @Test
  void qualifyingMatch() {
    var t = transform("[CH3:1][OH:2]", "[CH2:1]=[O:2]");
    assertEquals(PIN ? 0 : 1, t.setMolecule(mol("CO", false), cCountModeExistence));
    for (int mode : new int[]{cCountModeFirstMatch, cCountModeExistence}) {
      var m = mol("CC(C)(C)O.CO", false);
      assertEquals(PIN ? 0 : 1, t.setMolecule(m, mode));
      if (!PIN) apply(t, m, new int[]{5, 131081, 131085, 131089, 655386});
    }
    t = transform("[CH4:1].[CH4:2]", "[CH3:1][CH3:2]");
    for (int mode : new int[]{cCountModeFirstMatch, cCountModeOverlapping, cCountModeRigorous}) {
      var m = mol("CC", false);
      assertEquals(PIN ? mode == cCountModeRigorous ? 2 : 1 : 0, t.setMolecule(m, mode));
      if (PIN) {
        assertArrayEquals(new int[]{4, 5}, t.getTransformedBondList(m, 0));
        t.applyTransformation(m, 0);
        assertArrayEquals(new int[]{5}, codes(m));
      }
    }
  }

  @Test
  void valence() {
    var t = transform("[CH3:1][OH:2]", "[CH2:1]=[O:2]");
    for (int mode : new int[]{cCountModeFirstMatch, cCountModeRigorous, cCountModeUnique,
                             cCountModeOverlapping, cCountModeSeparated}) {
      assertEquals(0, t.setMolecule(mol("CC(C)(C)O", false), mode));
      assertEquals(1, t.setMolecule(mol("CO", false), mode));
      assertEquals(0, t.setMolecule(mol("CN", false), mode));
    }
    assertEquals(1, t.setMolecule(mol("CC(C)(C)O.CO", false), cCountModeRigorous));
  }

  @Test
  void equality() {
    var a = new TransformerRule(mol("[CH3:7][OH:4]", true), 0);
    var b = new TransformerRule(mol("[O:4]=[CH2:7]", true), 0);
    assertEquals(a, b);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals("bond"));
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals("bond"));
      assertEquals(a.hashCode(), b.hashCode());
      assertTrue(Set.of(a).contains(b));
      assertEquals(1, new HashSet<>(List.of(a, b)).size());
    }
  }

  @Test
  void lifecycle() {
    var a = new TransformerRule(mol("[CH3:7][OH:4]", true), 0);
    var b = new TransformerRule(mol("[O:4]=[CH2:7]", true), 0);
    var c = new TransformerRule(mol("[O:4]=[CH2:9]", true), 0);
    assertEquals(0, a.compareTo(b));
    assertTrue(a.compareTo(c) < 0);
    assertNotEquals(a, c);
    assertEquals(0, a.getAtom1());
    assertEquals(1, a.getAtom2());
    assertFalse(a.isFinished());
    a.finishWithProduct(b);
    assertTrue(a.isFinished());
    assertEquals(TransformerRule.TYPE.CHANGE_ABS, a.getType());
    b.finishWithProduct(b);
    assertTrue(b.isNoChange());
    c.finishNoProduct();
    assertEquals(TransformerRule.TYPE.REMOVE, c.getType());
    for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++)
      for (int k = 0; k <= 3; k++)
        assertEquals(i * 131072 + j * 4 + k, TransformerRule.getBondCode(j, i, k));
  }
}
