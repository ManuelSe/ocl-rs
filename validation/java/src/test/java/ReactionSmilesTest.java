import static com.actelion.research.chem.IsomericSmilesCreator.*;
import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionSmilesTest {
  private static final boolean PIN = true;
  private static final int H = MODE_MAKE_HYDROGEN_EXPLICIT;
  private static final int MAP = MODE_INCLUDE_MAPPING;
  private static final String AXIS = "FC=[C@]=CCl";
  private static final String OTHER = "FC=[C@@]=CCl";

  private static SmilesParser parser(int mode) {
    var p = new SmilesParser(mode | MODE_SINGLE_DOT_SEPARATOR);
    p.setRandomSeed(42);
    return p;
  }

  private static StereoMolecule read(SmilesParser p, String text) throws Exception {
    var m = new StereoMolecule();
    p.parse(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule read(String text) throws Exception {
    return read(parser(0), text);
  }

  private static int atom(StereoMolecule m, int map) {
    int found = -1;
    for (int a = 0; a < m.getAllAtoms(); a++)
      if (m.getAtomMapNo(a) == map) {
        assertEquals(-1, found);
        found = a;
      }
    assertTrue(found >= 0, "map " + map);
    return found;
  }

  private static void noMaps(StereoMolecule m) {
    for (int a = 0; a < m.getAllAtoms(); a++) assertEquals(0, m.getAtomMapNo(a));
  }

  private static void graph(StereoMolecule m, StereoMolecule copy, boolean mapped) {
    copy.ensureHelperArrays(cHelperCIP);
    assertEquals(m.getIDCode(), copy.getIDCode());
    if (!mapped) {
      noMaps(copy);
      return;
    }
    assertEquals(m.getAllAtoms(), copy.getAllAtoms());
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int a = atom(copy, m.getAtomMapNo(i));
      assertEquals(m.getAtomicNo(i), copy.getAtomicNo(a));
      assertEquals(m.getAtomMass(i), copy.getAtomMass(a));
      assertEquals(m.getAtomCharge(i), copy.getAtomCharge(a));
      assertEquals(m.getAtomCIPParity(i), copy.getAtomCIPParity(a));
      for (int j = 0; j < i; j++) {
        int left = m.getBond(i, j), right = copy.getBond(a, atom(copy, m.getAtomMapNo(j)));
        assertEquals(left < 0, right < 0);
        if (left >= 0) {
          assertEquals(m.getBondOrder(left), copy.getBondOrder(right));
          assertEquals(m.getBondCIPParity(left), copy.getBondCIPParity(right));
        }
      }
    }
  }

  private static StereoMolecule participant(int type, int bits, boolean reverse) throws Exception {
    boolean invert = (bits & (1 << type)) != 0;
    var m =
        read(
            switch (type) {
              case 0 -> "Br[C" + (invert ? "@@" : "@") + "](Cl)(F)[2H]";
              case 1 -> invert ? "F/C=C\\Cl" : "F/C=C/Cl";
              default -> invert ? OTHER : AXIS;
            });
    if (type == 0)
      assertEquals(invert ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(1));
    if (type == 1)
      assertEquals(
          invert ? cBondCIPParityZorM : cBondCIPParityEorP, m.getBondCIPParity(m.getBond(1, 2)));
    if (type == 2) assertTrue(m.isCentralAlleneAtom(2) && m.isAtomStereoCenter(2));
    for (int a = 0; a < m.getAllAtoms(); a++) m.setAtomMapNo(a, 17 + type * 100 + 7 * a, false);
    if (reverse) {
      m.swapAtoms(0, m.getAllAtoms() - 1);
      m.swapBonds(0, m.getAllBonds() - 1);
      m.ensureHelperArrays(cHelperAll);
    }
    return m;
  }

  @Test
  void stereoExchange() throws Exception {
    Set<String> classes = new HashSet<>();
    for (int input = 0; input < 8; input++)
      for (int output = 0; output < 8; output++) {
        var r = new Reaction();
        for (int type = 0; type < 3; type++) {
          r.addReactant(participant(type, input, (output & 1) != 0));
          r.addProduct(participant(2 - type, output, (input & 1) != 0));
        }
        String text = createReactionSmiles(r);
        assertEquals(text, createReactionSmiles(r, MAP));
        for (boolean mapped : new boolean[] {true, false}) {
          var copy = parser(0).parseReaction(mapped ? text : createReactionSmiles(r, 0));
          assertEquals(3, copy.getReactants());
          assertEquals(3, copy.getProducts());
          assertEquals(0, copy.getCatalysts());
          for (int i = 0; i < 6; i++) graph(r.getMolecule(i), copy.getMolecule(i), mapped);
          StringBuilder key = new StringBuilder();
          for (int i = 0; i < 6; i++) key.append(copy.getMolecule(i).getIDCode()).append('|');
          if (mapped) assertTrue(classes.add(key.toString()));
          else assertTrue(classes.contains(key.toString()));
        }
      }
    assertEquals(64, classes.size());
  }

  @Test
  void rolesAndCatalysts() throws Exception {
    assertEquals(">>", createReactionSmiles(new Reaction()));
    assertEquals(">>", createReactionSmarts(new Reaction()));
    var r =
        parser(0).parseReaction("[CH3:9][OH:6].c1ccccc1>[Pd:88].c1ccccc1>[CH2:9]=[O:6].c1ccccc1");
    for (int mode : new int[] {0, MAP, MODE_KEKULIZED_OUTPUT, MAP | MODE_KEKULIZED_OUTPUT}) {
      String text = createReactionSmiles(r, mode);
      String[] roles = text.split(">", -1);
      assertEquals(3, roles.length);
      for (int i : new int[] {0, 2}) {
        assertEquals((mode & MODE_KEKULIZED_OUTPUT) == 0, roles[i].contains("c"));
        assertEquals((mode & MAP) != 0, roles[i].contains(":9"));
      }
      assertEquals("[Pd].c1ccccc1", roles[1]);
      assertEquals(88, r.getCatalyst(0).getAtomMapNo(0));
      var split = parser(0).parseReaction(text);
      assertEquals(2, split.getReactants());
      assertEquals(2, split.getCatalysts());
      assertEquals(2, split.getProducts());
      var grouped = new SmilesParser().parseReaction(text);
      assertEquals(1, grouped.getReactants());
      assertEquals(1, grouped.getCatalysts());
      assertEquals(1, grouped.getProducts());
    }
  }

  @Test
  void queryRoles() throws Exception {
    String[] queries = {"[C:9](=[O:3])[N;H2:7]", "[C:9](=[O:3])[N;H1:7]", "[C:9](=[O:3])[N;H0:7]"};
    String[] targets = {"CC(=O)N", "CC(=O)NC", "CC(=O)N(C)C", "CC(=O)O", "CCN"};
    for (int left = 0; left < 3; left++)
      for (int right = 0; right < 3; right++) {
        var p = parser(SMARTS_MODE_IS_SMARTS);
        var source = p.parseReaction(queries[left] + ">[Pd:88]>" + queries[right]);
        String text = createReactionSmarts(source);
        assertEquals(text, createReactionSmiles(source, MAP | MODE_CREATE_SMARTS));
        assertTrue(text.contains(">[Pd]>"));
        for (boolean mapped : new boolean[] {true, false}) {
          var r =
              parser(SMARTS_MODE_IS_SMARTS)
                  .parseReaction(mapped ? text : createReactionSmiles(source, MODE_CREATE_SMARTS));
          for (int side = 0; side < 2; side++) {
            var q = r.getMolecule(side);
            assertTrue(q.isFragment());
            if (mapped) {
              assertEquals(7, q.getAtomicNo(atom(q, 7)));
              assertEquals(8, q.getAtomicNo(atom(q, 3)));
              assertEquals(6, q.getAtomicNo(atom(q, 9)));
            } else noMaps(q);
            for (int test = 0; test < targets.length; test++) {
              var search = new SSSearcher();
              search.setMol(q, read(targets[test]));
              assertEquals(test == (side == 0 ? left : right), search.isFragmentInMolecule(), text);
            }
          }
        }
      }
  }

  @Test
  void explicitAlleneControls() throws Exception {
    for (String s :
        List.of("FC([H])=[C@]=CCl", "[H]C(F)=[C@@]=CCl", "FC=[C@]=C([H])Cl", "FC=[C@@]=C(Cl)[H]")) {
      var m = read(parser(H), s);
      assertEquals(6, m.getAllAtoms());
      assertEquals(read(AXIS).getIDCode(), m.getIDCode());
      assertNotEquals(read(OTHER).getIDCode(), m.getIDCode());
    }
  }

  @Test
  void bracketHydrogens() throws Exception {
    for (String s :
        List.of(
            "F[CH]=[C@]=CCl",
            "FC=[C@]=[CH]Cl",
            "F[CH]=[C@]=[CH]Cl",
            "[CH](F)=[C@@]=[CH]Cl",
            "[H]C(F)=[C@@]=[CH]Cl",
            "F[CH]=[C@]=C([H])Cl",
            "F1.[CH]1=[C@@]=CCl",
            "FC=[C@]=[CH]1.Cl1",
            "Cl1.FC=[C@]=[CH]1"))
      for (boolean flip : new boolean[] {false, true}) {
        String text = flip ? s.replace("@@", "X").replace("@", "@@").replace("X", "@") : s;
        String expected = read(flip ? OTHER : AXIS).getIDCode();
        assertEquals(expected, read(text).getIDCode(), text);
        if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> read(parser(H), text));
        else {
          var m = read(parser(H), text);
          assertEquals(expected, m.getIDCode(), text);
          assertEquals(4 + text.split("H", -1).length, m.getAllAtoms(), text);
          assertEquals(expected, read(createSmiles(m)).getIDCode());
        }
      }
  }

  @Test
  void mappedAlleneReadBack() throws Exception {
    var r = new Reaction();
    r.addReactant(participant(2, 0, false));
    r.addProduct(participant(2, 4, false));
    String out = createReactionSmiles(r);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> parser(H).parseReaction(out));
    else {
      var copy = parser(H).parseReaction(out);
      for (int i = 0; i < 2; i++) {
        var m = copy.getMolecule(i);
        assertEquals(7, m.getAllAtoms());
        assertEquals(r.getMolecule(i).getIDCode(), m.getIDCode());
        assertEquals(
            2, m.getExplicitHydrogens(atom(m, 224)) + m.getExplicitHydrogens(atom(m, 238)));
      }
    }
  }

  @Test
  void freshAllenes() throws Exception {
    for (String s : List.of(AXIS, "FCC=[C@]=CCl", "FCC=[C@]=CCCCl")) {
      var r = parser(0).parseReaction(s + ">>" + s);
      assertEquals(read(s).getIDCode(), r.getProduct(0).getIDCode());
    }
  }

  @Test
  void longerProduct() throws Exception {
    for (int role = 0; role < 3; role++) {
      String s = "FCC=[C@]=CCCCl";
      String input =
          switch (role) {
            case 0 -> AXIS + "." + s + ">>C";
            case 1 -> AXIS + ">" + s + ">C";
            default -> AXIS + ">>" + s;
          };
      if (PIN)
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> parser(0).parseReaction(input));
      else {
        var r = parser(0).parseReaction(input);
        var m =
            switch (role) {
              case 0 -> r.getReactant(1);
              case 1 -> r.getCatalyst(0);
              default -> r.getProduct(0);
            };
        assertEquals(read(s).getIDCode(), m.getIDCode());
      }
    }
  }

  @Test
  void reusedHand() throws Exception {
    for (int mode : new int[] {0, H}) {
      var p = parser(mode);
      var left = read(p, "[H]C(F)=[C@@]=CCl");
      var right = read(p, "FC([H])=[C@]=CCl");
      assertEquals(read(AXIS).getIDCode(), left.getIDCode());
      assertEquals(read(PIN ? OTHER : AXIS).getIDCode(), right.getIDCode());
    }
  }

  @Test
  void retainedIsotopeAndCharge() throws Exception {
    for (String s : List.of("[H+:27].[Cl-:3]", "[2H:27][Cl:3]", "[3H:27][Cl:3]")) {
      var r = parser(H).parseReaction(s + ">>" + s);
      String out = createReactionSmiles(r);
      var copy = parser(H).parseReaction(out);
      for (int i = 0; i < r.getMolecules(); i++) graph(r.getMolecule(i), copy.getMolecule(i), true);
    }
    var m = read("[H:27][Cl:3]");
    assertEquals(1, m.getAllAtoms());
    assertEquals("[ClH:3]", new IsomericSmilesCreator(m, MAP).getSmiles());
  }

  @Test
  void protonMap() throws Exception {
    for (String left : List.of("[H:27][Cl:3]", "[Cl:3][H:27]")) {
      var r = parser(H).parseReaction(left + ">>[H+:27].[Cl-:3]");
      assertEquals(2, r.getReactant(0).getAllAtoms());
      assertEquals(1, r.getReactant(0).getAtomicNo(atom(r.getReactant(0), 27)));
      String text = createReactionSmiles(r);
      var copy = parser(H).parseReaction(text);
      var m = copy.getReactant(0);
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getExplicitHydrogens(atom(m, 3)));
      if (PIN) assertEquals("[ClH:3]>>[H+:27].[Cl-:3]", text);
      else graph(r.getReactant(0), m, true);
      assertEquals(1, copy.getProduct(0).getAtomCharge(atom(copy.getProduct(0), 27)));
      assertEquals(-1, copy.getProduct(1).getAtomCharge(atom(copy.getProduct(1), 3)));
      assertEquals(27, r.getReactant(0).getAtomMapNo(atom(r.getReactant(0), 27)));
      assertFalse(createReactionSmiles(r, 0).contains(":"));
    }
  }

  @Test
  void mappedHydrogenStereo() throws Exception {
    for (String s :
        List.of(
            "F[C@]([H:5])(Br)Cl",
            "[H:5][C@@](F)(Br)Cl",
            "[H:5][C@@]1(F)CCCO1",
            "[H:5][C@@]1(F)COCC1",
            "F/C([H:5])=C([H:7])/Cl",
            "F/C([H:5])=C([H:7])\\Cl",
            "FC([H:5])=[C@]=C([H:7])Cl",
            "[H:5]C(F)=[C@]=C(Cl)[H:7]",
            "[H:5][n:3]1cccc1",
            "[H:5][NH3+:1]",
            "[H:5][O-:2]",
            "[H:5]O[H:7]",
            "[H:5]C([H:7])(F)Cl")) {
      var m = read(parser(H), s);
      String id = m.getIDCode();
      String text = new IsomericSmilesCreator(m, MAP).getSmiles();
      assertEquals(!PIN, text.contains("[H:5]"), s);
      assertEquals(!PIN && s.contains(":7]"), text.contains("[H:7]"), s);
      var back = read(parser(H), text);
      assertEquals(id, back.getIDCode(), text);
      assertEquals(id, m.getIDCode());
      if (!PIN)
        for (int map : new int[] {5, 7})
          if (s.contains(":" + map + "]")) {
            int a = atom(back, map);
            assertEquals(1, back.getAtomicNo(a));
            assertEquals(0, back.getAtomMass(a));
            assertEquals(1, back.getAllConnAtoms(a));
            assertEquals(1, back.getBondOrder(back.getConnBond(a, 0)));
          }
    }
  }

  @Test
  void noNewChirality() {
    var m = new StereoMolecule();
    int[][] p = {{0, 0, 0}, {1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, -1}};
    for (int i = 0; i < 5; i++) {
      m.addAtom(new int[] {6, 17, 9, 1, 1}[i]);
      m.getAtomCoordinates(i).set(p[i][0], p[i][1], p[i][2]);
      if (i != 0) m.addBond(0, i, cBondTypeSingle);
    }
    m.setAtomMapNo(3, 71, false);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(cAtomParityNone, m.getAtomParity(0));
    assertFalse(new IsomericSmilesCreator(m, MAP).getSmiles().contains("@"));
  }
}
