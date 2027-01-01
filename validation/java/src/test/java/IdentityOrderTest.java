import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class IdentityOrderTest {
  @Test
  void mirrors() {
    for (int n = 1; n <= 5; n++) {
      int[] choices = {12, 8, 9, 3, 7};
      for (int k = 0; k < choices.length; k++) {
        int[] options = new int[n];
        for (int i = 0; i < n; i++) options[i] = choices[(k + i) % choices.length];
        int[] tail = Arrays.copyOfRange(options, 1, n + 2);
        tail[n - 1] = tail[n] = -1;
        int[] copy = options.clone();
        assertArrayEquals(tail, IdentityOrderAccess.remaining(options));
        assertArrayEquals(copy, options);
      }
    }
  }

  @Test
  void parityPriority() {
    var all = new ArrayList<int[]>();
    for (int atom : new int[] {0, 20})
      for (int type : new int[] {Molecule.cESRTypeAnd, Molecule.cESRTypeOr})
        for (int group : new int[] {0, 1, 31})
          for (int rank : new int[] {1, 3, 9}) all.add(new int[] {atom, group, type, rank});
    Comparator<int[]> order =
        Comparator.<int[]>comparingInt(r -> r[2])
            .thenComparingInt(r -> r[1])
            .thenComparingInt(r -> -r[3]);
    for (int[] a : all)
      for (int[] b : all) {
        int expected = Integer.signum(order.compare(a, b));
        assertEquals(expected, Integer.signum(IdentityOrderAccess.compare(a, b)));
      }
  }

  @Test
  void orderedRanks() {
    var m = new SmilesParser().parseMolecule("F[C@H](Cl)Br");
    var c = new Canonizer(m);
    String key = c.getIDCode();
    List<int[]> rows = new ArrayList<>();
    for (int mask = 0; mask < 32; mask++) {
      int[] ranks = new int[Integer.bitCount(mask)];
      int n = 0;
      for (int bit = 0; bit < 5; bit++) if ((mask & (1 << bit)) != 0) ranks[n++] = bit + 1;
      rows.add(ranks);
    }
    rows.add(new int[] {1, 1, 3});
    rows.add(new int[] {1, 1, 4});
    for (int[] a : rows)
      for (int[] b : rows) {
        int expected =
            a.length == b.length ? Arrays.compare(a, b) : Integer.compare(a.length, b.length);
        assertEquals(
            Integer.signum(expected), Integer.signum(IdentityOrderAccess.compare(c, a, b)));
      }
    assertEquals(key, c.getIDCode());
  }
}
