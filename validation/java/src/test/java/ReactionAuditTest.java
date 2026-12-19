import static com.actelion.research.chem.Molecule.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionAuditTest {
  private static StereoMolecule mapped(String smiles, int... maps) {
    var m = Runner.parse(smiles);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(maps.length, m.getAllAtoms());
    for (int i = 0; i < maps.length; i++) m.setAtomMapNo(i, maps[i], false);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static Reaction oxidation() {
    var r = new Reaction();
    r.addReactant(mapped("CO", 6, 8));
    r.addProduct(mapped("C=O", 6, 8));
    return r;
  }

  private static void checkMaps(Reaction r, int c, int o) {
    assertEquals(2, r.getMolecules());
    for (int i = 0; i < 2; i++) {
      var m = r.getMolecule(i);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(2, m.getAllAtoms());
      assertEquals(6, m.getAtomicNo(0));
      assertEquals(8, m.getAtomicNo(1));
      assertEquals(c, m.getAtomMapNo(0));
      assertEquals(o, m.getAtomMapNo(1));
    }
  }

  @Test
  void freshMapMaximum() throws Exception {
    var r = oxidation();
    r.validateMapping();
    checkMaps(r, 1, 2);
    var compact = new Reaction(r);
    assertEquals(2, compact.getHighestMapNo());
    assertArrayEquals(new boolean[] {false, true, true}, compact.getReactionCenterMapNos());
    var erased = oxidation();
    erased.removeAtomMapping(false);
    checkMaps(erased, 0, 0);
    assertEquals(0, erased.getHighestMapNo());
    assertNull(erased.getReactionCenterMapNos());
  }

  @Test
  void staleMapMaximum() throws Exception {
    // reaction-002. Exercise both edits separately, without mutating a child directly.
    var compact = oxidation();
    compact.validateMapping();
    checkMaps(compact, 1, 2);
    assertEquals(8, compact.getHighestMapNo());
    var erased = oxidation();
    assertEquals(8, erased.getHighestMapNo());
    erased.removeAtomMapping(false);
    checkMaps(erased, 0, 0);
    assertEquals(8, erased.getHighestMapNo());
    assertArrayEquals(new boolean[9], erased.getReactionCenterMapNos());
  }

  private static void center(String product, boolean swapped, boolean inverted, boolean flagged)
      throws Exception {
    var a = mapped("F[C@](Cl)(Br)I", 1, 2, 3, 4, 5);
    var b = mapped(product, swapped ? 3 : 1, 2, swapped ? 1 : 3, 4, 5);
    var r = new Reaction();
    r.addReactant(a);
    r.addProduct(b);
    r.validateMapping();
    assertTrue(r.isMapped());
    for (var m : List.of(a, b)) {
      m.ensureHelperArrays(cHelperCIP);
      int[] z = {0, 9, 6, 17, 35, 53};
      assertEquals(4, m.getConnAtoms(1));
      for (int i = 0; i < 5; i++) {
        assertEquals(z[m.getAtomMapNo(i)], m.getAtomicNo(i));
        if (i != 1) assertEquals(1, m.getBondOrder(m.getBond(1, i)));
      }
    }
    assertEquals(cAtomCIPParitySorP, a.getAtomCIPParity(1));
    assertEquals(inverted ? cAtomCIPParityRorM : cAtomCIPParitySorP, b.getAtomCIPParity(1));
    assertEquals(!inverted, a.getIDCode().equals(b.getIDCode()));
    assertArrayEquals(new boolean[] {false, false, flagged, false, false, false},
        r.getReactionCenterMapNos());
  }

  @Test
  void sameOrderCenter() throws Exception {
    center("F[C@](Cl)(Br)I", false, false, false);
    center("F[C@@](Cl)(Br)I", false, true, true);
  }

  @Test
  void permutedCenter() throws Exception {
    // reaction-003. Swapping F and Cl reverses the SMILES winding convention.
    center("Cl[C@@](F)(Br)I", true, false, true);
    center("Cl[C@](F)(Br)I", true, true, false);
  }

  private static String substitution(boolean split) {
    var r = new Reaction();
    r.addReactant(mapped("CCl", 1, 2));
    r.addReactant(mapped("[OH-]", 3));
    if (split) {
      r.addProduct(mapped("CO", 1, 3));
      r.addProduct(mapped("[Cl-]", 2));
    } else {
      r.addProduct(mapped("CO.[Cl-]", 1, 3, 2));
    }
    return ReactionEncoder.encode(r, false, ReactionEncoder.INCLUDE_RXN_CODE_ONLY);
  }

  private static List<String> codes(String s, boolean reactants, boolean products) {
    var result = new ArrayList<String>();
    for (byte[] code : ReactionEncoder.getMoleculeIDCodes(s.getBytes(UTF_8), reactants, products))
      result.add(new String(code, UTF_8));
    return result;
  }

  @Test
  void separateParticipantCodes() {
    var grouped = substitution(false);
    String[] expected = grouped.split("[ !]");
    assertEquals(3, expected.length);
    assertEquals(List.of(expected), codes(grouped, true, true));
    String split = substitution(true);
    assertEquals(4, split.split("[ !]").length);
    assertEquals(List.of(split.split("!")[1].split(" ")), codes(split, false, true));
    var decoded = ReactionEncoder.decode(split, true);
    assertEquals(2, decoded.getReactants());
    assertEquals(2, decoded.getProducts());
    assertEquals(Set.of(Runner.parse("CCl").getIDCode(), Runner.parse("[OH-]").getIDCode()),
        Set.of(decoded.getReactant(0).getIDCode(), decoded.getReactant(1).getIDCode()));
  }

  @Test
  void crossedParticipantBoundary() {
    // reaction-004. Even reactants-only extraction includes a product.
    String s = substitution(true);
    String[] fields = s.split("[ !]");
    String joined = fields[1] + "!" + fields[2];
    assertEquals(List.of(fields[0], joined), codes(s, true, false));
    assertEquals(List.of(fields[0], joined, fields[2], fields[3]), codes(s, true, true));
  }
}
