import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class RecursiveGroupTest {
  private static final boolean PIN = true;

  private static byte[] bytes(String s) {
    return s.getBytes(StandardCharsets.US_ASCII);
  }

  private static StereoMolecule read(SmilesParser p, String s) throws Exception {
    var m = new StereoMolecule();
    p.parse(m, bytes(s));
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertTrue(m.isFragment());
    return m;
  }

  private static boolean hit(StereoMolecule q, String s) {
    SSSearcher search = new SSSearcher();
    search.setMol(q, new SmilesParser().parseMolecule(s));
    return search.isFragmentInMolecule();
  }

  private static void positive(StereoMolecule q) {
    assertTrue(hit(q, "NC=O"));
    assertTrue(hit(q, "CC(=O)NC"));
    assertFalse(hit(q, "NCO"));
  }

  @Test
  void reversedAndDisconnected() throws Exception {
    for (int mode :
        new int[] {SmilesParser.SMARTS_MODE_IS_SMARTS, SmilesParser.SMARTS_MODE_GUESS}) {
      var parser = new SmilesParser(mode);
      for (String s : List.of("N-C=O", "[$(C=O)]N")) {
        var q = new StereoMolecule();
        parser.parse(q, bytes(s));
        q.setFragment(true);
        q.ensureHelperArrays(Molecule.cHelperNeighbours);
        assertEquals(2, q.getBonds());
        positive(q);
        assertFalse(hit(q, "NCC=O"));
        assertFalse(hit(q, "N.C=O"));
      }
      var separated = read(parser, "N.[$(C=O)]");
      assertEquals(1, separated.getBonds());
      assertTrue(hit(separated, "N.C=O"));
      assertTrue(hit(separated, "NCC=O"));
      assertFalse(hit(separated, "NCO"));
      var excluded = read(parser, "[N;!$(N-C=O)]");
      assertTrue(hit(excluded, "NCC=O"));
      assertFalse(hit(excluded, "NC=O"));
    }
  }

  private static void adjacent(int mode) throws Exception {
    var p = new SmilesParser(mode);
    for (String s : List.of("N[$(C=O)]", "N-[$(C=O)]")) {
      var q = read(p, s);
      assertEquals(3, q.getAtoms());
      assertEquals(PIN ? 1 : 2, q.getBonds());
      assertEquals(2, q.getBondOrder(q.getBond(1, 2)));
      if (PIN) assertEquals(-1, q.getBond(0, 1));
      else assertEquals(1, q.getBondOrder(q.getBond(0, 1)));
      positive(q);
      assertEquals(PIN, hit(q, "NCC=O"));
      assertEquals(PIN, hit(q, "N.C=O"));
    }
    var afterBranch = read(p, "N(C)[$(C=O)]");
    assertTrue(hit(afterBranch, "CNC=O"));
    assertEquals(PIN, hit(afterBranch, "CN.C=O"));
    var continuation = read(p, "N[$(C=O)]C");
    assertTrue(hit(continuation, "NC(C)=O"));
    assertEquals(PIN, hit(continuation, "N.CC=O"));
  }

  private static void queryBond(int mode) throws Exception {
    var p = new SmilesParser(mode);
    if (PIN) assertThrowsExactly(ArrayIndexOutOfBoundsException.class, () -> read(p, "N~[$(C-O)]"));
    else {
      var q = read(p, "N~[$(C-O)]");
      assertTrue(p.isSmarts());
      assertEquals(2, q.getBonds());
      assertTrue(hit(q, "NCO"));
      assertTrue(hit(q, "N=CO"));
      assertFalse(hit(q, "NCCO"));
      assertFalse(hit(q, "N.CO"));
    }
  }

  private static void recognition(int mode) throws Exception {
    var p = new SmilesParser(mode);
    for (String q : List.of("[$(C=O)]", "[$(C=O)]N", "N.[$(C=O)]")) {
      read(p, q);
      assertEquals(!PIN, p.isSmarts());
      p.parse(new StereoMolecule(), bytes("CC"));
      assertFalse(p.isSmarts());
    }
  }

  @Test
  void groupAttachment() {
    int smart = SmilesParser.SMARTS_MODE_IS_SMARTS, guess = SmilesParser.SMARTS_MODE_GUESS;
    assertAll(
        () -> adjacent(smart),
        () -> adjacent(guess),
        () -> queryBond(smart),
        () -> queryBond(guess),
        () -> recognition(smart),
        () -> recognition(guess));
  }
}
