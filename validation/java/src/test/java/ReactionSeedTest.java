import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionSeedTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    var m = parser.parseMolecule(s);
    assertNotNull(m, s);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static void paired(StereoMolecule m, int a, int b, boolean automatic) {
    assertEquals(m.getAtomicNo(a), m.getAtomicNo(b));
    assertEquals(m.getAtomMass(a), m.getAtomMass(b));
    int label = m.getAtomMapNo(a);
    assertTrue(label > 0);
    assertEquals(label, m.getAtomMapNo(b));
    assertEquals(automatic, m.isAutoMappedAtom(a));
    assertEquals(automatic, m.isAutoMappedAtom(b));
    for (int i = 0; i < m.getAtoms(); i++)
      if (i != a && i != b) assertNotEquals(label, m.getAtomMapNo(i));
  }

  @Test
  void seededRecursion() {
    for (var s : List.of("[CH3:2]CO.[CH3:2]C=O", "[CH3:2]C=O.[CH3:2]CO")) {
      var m = mol(s);
      m.setAtomMapNo(1, 6, true);
      m.setAtomMapNo(4, 6, true);
      var identity = m.getIDCode();
      var mapper = new MoleculeAutoMapper(m);
      for (int i = 0; i < 2; i++) {
        mapper.autoMap();
        paired(m, 0, 3, false);
        paired(m, 1, 4, true);
        paired(m, 2, 5, true);
        assertEquals(2, m.getAtomMapNo(0));
        assertEquals(1, m.getAtomMapNo(1));
        assertEquals(3, m.getAtomMapNo(2));
        assertEquals(identity, new StereoMolecule(m).getIDCode());
      }
    }
  }

  @Test
  void matchedFragments() {
    var m = mol("[CH3:1]C(F)O.[CH3:1]C(O)F");
    AutoMapper mapper = new MoleculeAutoMapper(m);
    mapper.autoMap();
    paired(m, 0, 4, false);
    paired(m, 1, 5, true);
    paired(m, 2, 7, true);
    paired(m, 3, 6, true);
  }

  @Test
  void incompatibleNeighbors() {
    for (String s :
        List.of("[CH3:1]C.[CH3:1]N", "[CH3:1][13CH3].[CH3:1]C", "[CH3:1]O.[CH3:1][18OH]")) {
      var m = mol(s);
      new MoleculeAutoMapper(m).autoMap();
      paired(m, 0, 2, false);
      assertEquals(0, m.getAtomMapNo(1));
      assertEquals(0, m.getAtomMapNo(3));
    }
    var m = mol("CO.CO");
    m.setAtomMapNo(1, 1, true);
    m.setAtomMapNo(3, 1, true);
    new MoleculeAutoMapper(m).autoMap();
    for (int i = 0; i < 4; i++) assertEquals(0, m.getAtomMapNo(i));
  }

  @Test
  void sparseSeed() {
    for (int n : new int[] {4, 5, 42, 999}) {
      var m = mol("[CH3:" + n + "]O.[CH2:" + n + "]=O");
      assertEquals(4, m.getAtoms());
      AutoMapper mapper = new MoleculeAutoMapper(m);
      if (PIN && n > 4) {
        assertThrows(ArrayIndexOutOfBoundsException.class, mapper::autoMap);
        assertEquals(0, m.getAtomMapNo(1));
        assertEquals(0, m.getAtomMapNo(3));
      } else {
        for (int i = 0; i < 2; i++) {
          mapper.autoMap();
          paired(m, 1, 3, true);
          assertEquals(1, m.getAtomMapNo(1));
        }
      }
      paired(m, 0, 2, false);
      assertEquals(n, m.getAtomMapNo(0));
    }
    var m = mol("[CH3:1][CH2:42]O.[CH3:1][CH:42]=O");
    var mapper = new MoleculeAutoMapper(m);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, mapper::autoMap);
    else {
      mapper.autoMap();
      paired(m, 2, 5, true);
      assertEquals(2, m.getAtomMapNo(2));
    }
    paired(m, 0, 3, false);
    paired(m, 1, 4, false);
    assertEquals(1, m.getAtomMapNo(0));
    assertEquals(42, m.getAtomMapNo(1));
  }

  private static void ruleType(TransformerRule r, String name) {
    var type = TransformerRule.TYPE.valueOf(name);
    assertSame(type, r.getType());
    assertEquals(type != TransformerRule.TYPE.UNKNOWN, r.isFinished());
    assertEquals(type == TransformerRule.TYPE.NO_CHANGE, r.isNoChange());
  }

  @Test
  void ruleTransitions() {
    var source = mol("[CH3:1][OH:2]");
    var product = mol("[O:2]=[CH2:1]");
    var all = EnumSet.noneOf(TransformerRule.TYPE.class);
    for (String name : List.of("UNKNOWN", "NO_CHANGE", "CHANGE_ABS", "CREATE", "REMOVE")) {
      var r = new TransformerRule(source, 0);
      switch (name) {
        case "NO_CHANGE" -> r.finishWithProduct(new TransformerRule(source, 0));
        case "CHANGE_ABS" -> r.finishWithProduct(new TransformerRule(product, 0));
        case "CREATE" -> r.finishProductOnly();
        case "REMOVE" -> r.finishNoProduct();
      }
      ruleType(r, name);
      all.add(r.getType());
      if (name.equals("CREATE"))
        continue; // Bond creation is characterized by TransformationTest.newOrders.
      var m = mol("CCO");
      int[] match = {1, 2};
      boolean[] handled = new boolean[2];
      boolean change = name.equals("CHANGE_ABS"), remove = name.equals("REMOVE");
      assertEquals(change ? 131082 : -1, r.addBondCode(m, match, handled));
      assertArrayEquals(new boolean[] {false, change || remove}, handled);
      assertEquals(1, m.getBondOrder(1));
      assertEquals(change || remove, r.adaptBondOrder(m, match));
      if (remove) m.deleteMarkedAtomsAndBonds();
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(remove ? 1 : 2, m.getAllBonds());
      assertEquals(1, m.getBondOrder(m.getBond(0, 1)));
      if (remove) assertEquals(-1, m.getBond(1, 2));
      else assertEquals(change ? 2 : 1, m.getBondOrder(m.getBond(1, 2)));
    }
    all.add(relativeRule().getType());
    assertEquals(Set.of(TransformerRule.TYPE.values()), all);
  }

  private static TransformerRule relativeRule() {
    var source = mol("[CH3:1][CH3:2]");
    source.setBondQueryFeature(0, cBondTypeDouble, true);
    var product = mol("[CH2:1]=[CH2:2]");
    product.setBondQueryFeature(0, cBondTypeTriple, true);
    var rule = new TransformerRule(source, 0);
    rule.finishWithProduct(new TransformerRule(product, 0));
    ruleType(rule, "CHANGE_DIF");
    return rule;
  }

  @Test
  void relativeBondOrder() {
    var r = relativeRule();
    int[] reversed = {1, 0};
    for (int order = 1; order <= 3; order++) {
      var m = mol(List.of("CC", "C=C", "C#C").get(order - 1));
      boolean[] handled = {false};
      assertEquals(order == 3 ? -1 : 4 + order + 1, r.addBondCode(m, reversed, handled));
      assertEquals(order < 3, handled[0]);
      assertEquals(order, m.getBondOrder(0));
      assertEquals(order < 3, r.adaptBondOrder(m, reversed));
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(Math.min(3, order + 1), m.getBondOrder(0));
    }
  }

  @Test
  void arrowAndMapRemoval() {
    var r = new Reaction();
    r.addReactant(mol("[CH3:1][OH:2]"));
    r.addProduct(mol("[O:2]=[CH2:1]"));
    var arrow = new ReactionArrow();
    arrow.setCoordinates(6, 8, 0, 0);
    var drawings = new DrawingObjectList();
    drawings.add(arrow);
    r.setDrawingObjects(drawings);
    String code =
        ReactionEncoder.encode(
            r, false, ReactionEncoder.INCLUDE_DEFAULT | ReactionEncoder.INCLUDE_DRAWING_OBJECTS);
    var copy = ReactionEncoder.decode(code, true);
    var item = assertInstanceOf(ReactionArrow.class, copy.getDrawingObjects().get(0));
    assertEquals("arrow", item.getTypeString());
    assertTrue(arrow.isOnProductSide(0, 0));
    assertFalse(arrow.isOnProductSide(6, 8));
    assertEquals(10, arrow.getLength());
    var mapper = new MCSReactionMapper();
    for (int i = 0; i < 2; i++) {
      var m = copy.getMolecule(i);
      assertEquals(2, m.getAtoms());
      for (int atom = 0; atom < 2; atom++)
        assertEquals(m.getAtomicNo(atom) == 6 ? 1 : 2, m.getAtomMapNo(atom));
    }
    mapper.removeMapping(copy);
    for (int i = 0; i < 2; i++) {
      var m = copy.getMolecule(i);
      assertEquals(i + 1, m.getBondOrder(0));
      for (int atom = 0; atom < 2; atom++) {
        assertEquals(0, m.getAtomMapNo(atom));
        assertTrue(r.getMolecule(i).getAtomMapNo(atom) > 0);
      }
    }
    assertSame(item, copy.getDrawingObjects().get(0));
  }
}
