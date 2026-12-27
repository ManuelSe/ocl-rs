import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SmartsGuessTest {
  private static final boolean PIN = true;
  private static final int GUESS = SMARTS_MODE_GUESS;

  private static StereoMolecule parse(SmilesParser parser, String text) throws Exception {
    StereoMolecule m = new StereoMolecule();
    parser.parse(m, text);
    return m;
  }

  private static boolean matches(StereoMolecule fragment, String target) throws Exception {
    SSSearcher s = new SSSearcher();
    s.setMol(fragment, parse(new SmilesParser(), target));
    return s.isFragmentInMolecule();
  }

  @Test
  void amine() throws Exception {
    for (String query : List.of("[C,N][NH2]", "[NH2][N,C]")) {
      for (int mode : new int[] {GUESS, SMARTS_MODE_IS_SMARTS}) {
        SmilesParser parser = new SmilesParser(mode);
        StereoMolecule q = parse(parser, query);
        assertTrue(q.isFragment());
        assertTrue(matches(q, "CN"));
        assertTrue(matches(q, "CCN"));
        assertFalse(matches(q, "CO"));
        assertEquals(PIN && mode == GUESS, matches(q, "CN(C)C"));
        assertEquals(PIN && mode == GUESS, matches(q, "CNC"));
        assertEquals(!PIN, parser.isSmarts());
      }
    }
  }

  @Test
  void symbolLists() throws Exception {
    String[] symbols = {"B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"};
    int[] numbers = {5, 6, 7, 8, 9, 15, 16, 17, 35, 53};
    for (int mode : new int[] {GUESS, SMARTS_MODE_IS_SMARTS}) {
      SmilesParser parser = new SmilesParser(mode);
      for (int i = 0; i < symbols.length; i++) {
        for (int j = 0; j < symbols.length; j++) {
          if (i == j) continue;
          String text = "[" + symbols[i] + "," + symbols[j] + "]";
          StereoMolecule q = parse(parser, text);
          assertArrayEquals(new int[] {numbers[Math.min(i, j)], numbers[Math.max(i, j)]},
              q.getAtomList(0), text);
          assertEquals(!PIN, parser.isSmarts(), text);
        }
      }
      for (String text : List.of("[c,n]", "[N,O,S]", "[O,O]", "[N,O][Cl,Br]")) {
        parse(parser, text);
        assertEquals(!PIN, parser.isSmarts(), text);
      }
    }
  }

  @Test
  void reaction() throws Exception {
    for (String text : List.of("[C,N][NH2]>>CC", "CC>>[C,N][NH2]")) {
      var rxn = new SmilesParser(GUESS).parseReaction(text);
      var ref = new SmilesParser(SMARTS_MODE_IS_SMARTS).parseReaction(text);
      int list = text.startsWith("[") ? 0 : 1;
      assertEquals(2, rxn.getMolecules());
      assertEquals(!PIN, rxn.getMolecule(1 - list).isFragment());
      assertEquals(PIN, matches(rxn.getMolecule(list), "CN(C)C"));
      for (int i = 0; i < 2; i++) {
        assertTrue(ref.getMolecule(i).isFragment());
        assertEquals(!PIN, ref.getMolecule(i).getIDCode().equals(rxn.getMolecule(i).getIDCode()));
      }
    }
  }

  @Test
  void ordinary() throws Exception {
    SmilesParser parser = new SmilesParser(GUESS);
    for (String text : List.of("[#6,#7]", "[!N;!O]", "C~N", "C@C", "C-,=N")) {
      assertTrue(parse(parser, text).isFragment());
      assertTrue(parser.isSmarts(), text);
      for (String ordinary : List.of("CC", "N#N", "C=C", "c1ccccc1", "[13CH3]O", "[NH4+]")) {
        assertFalse(parse(parser, ordinary).isFragment());
        assertFalse(parser.isSmarts(), ordinary);
      }
    }
    assertThrows(Exception.class, () -> parse(new SmilesParser(), "[C,N]"));
  }

  @Test
  void alternatives() throws Exception {
    SmilesParser parser = new SmilesParser();
    String[] left = {"CH3", "NH2"}, right = {"OH", "SH", "F"};
    for (String suffix : List.of("", "[Cl,Br]")) {
      List<String> expected = new ArrayList<>();
      for (String y : right) for (String x : left) expected.add("[" + x + "][" + y + "]" + suffix);
      assertEquals(expected, Arrays.asList(parser.enumerateSmarts("[CH3,NH2][OH,SH,F]" + suffix)));
    }
    assertArrayEquals(new String[] {"[C,N]"}, parser.enumerateSmarts("[C,N]"));
    assertArrayEquals(new String[] {"CO"}, parser.enumerateSmarts("CO"));
  }
}
