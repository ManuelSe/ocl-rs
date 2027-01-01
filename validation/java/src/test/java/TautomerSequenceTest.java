import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class TautomerSequenceTest {
  private static final int COUNT = 9;

  private static StereoMolecule substrate(int offset) {
    String input =
        (offset == 0 ? "" : "C".repeat(offset + 1) + ".")
            + String.join(".", Collections.nCopies(COUNT, "CC=O"));
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    StereoMolecule m = parser.parseMolecule(input);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(offset + COUNT * 2, m.getBonds());
    return m;
  }

  private static int order(int mask, int i) {
    return ((mask >> (i / 2)) & 1) == (i % 2) ? 1 : 2;
  }

  // The first differing word decides. Within a word inspect the highest
  // position first. At position 15 the high bit is the sign bit.
  private static int compare(int offset, int x, int y) {
    for (int start = 0; start < offset + 2 * COUNT; start += 16) {
      for (int j = 15; j >= 0; j--) {
        int i = start + j - offset;
        if (i < 0 || i >= COUNT * 2) continue;
        int diff = order(x, i) - order(y, i);
        if (diff != 0) return j == 15 ? -diff : diff;
      }
    }
    return 0;
  }

  private static int mask(StereoMolecule m, int offset) {
    int value = 0;
    for (int i = 0; i < offset; i++) assertEquals(1, m.getBondOrder(i));
    for (int j = 0; j < COUNT; j++) {
      int bond = offset + 2 * j;
      int first = m.getBondOrder(bond);
      assertTrue(first == 1 || first == 2);
      assertEquals(3 - first, m.getBondOrder(bond + 1));
      value |= (first - 1) << j;
    }
    return value;
  }

  @Test
  void allAlignments() {
    for (int offset = 0; offset < 16; offset++) {
      var m = substrate(offset);
      var helper = new TautomerHelper(m);
      assertEquals(COUNT, helper.getAtomRegionCount());
      var out = new StereoMolecule();
      var seen = new HashSet<Integer>();
      int previous = -1;
      for (int n = 0; n < 1 << COUNT; n++) {
        assertSame(out, helper.getNextTautomer(out));
        int current = mask(out, offset);
        assertTrue(seen.add(current));
        if (n > 0) assertEquals(-1, compare(offset, previous, current));
        previous = current;
      }
      assertNull(helper.getNextTautomer(out));
      assertEquals(0, mask(m, offset));
    }
  }

  @Test
  void rewriteAndCompare() {
    for (int offset : new int[] {0, 14, 15}) {
      var m = substrate(offset);
      var helper = new TautomerHelper(m);
      var key = new OrderKeyAccess(helper, m);
      var original = new OrderKeyAccess(helper, m);
      var out = m.getCompactCopy();
      int last = 0;
      for (int n = 1; n <= 1 << COUNT; n++) {
        int index = n % (1 << COUNT);
        int next = index ^ (index >>> 1);
        int diff = last ^ next;
        assertEquals(1, Integer.bitCount(diff));
        int first = 2 * Integer.numberOfTrailingZeros(diff);
        for (int j = 0; j < 2; j++) key.edit(offset + first + j, order(next, first + j));
        key.restore(out);
        assertEquals(next, mask(out, offset));
        assertEquals(compare(offset, 0, next), Integer.signum(original.compare(key)));
        assertEquals(0, new OrderKeyAccess(helper, out).compare(key));
        last = next;
      }
    }
  }
}
