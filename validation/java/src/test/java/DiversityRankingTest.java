import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import java.util.*;
import org.junit.jupiter.api.Test;

class DiversityRankingTest {
  private static final boolean PIN = true;

  static DiversitySelector fresh() {
    var s = new DiversitySelector();
    s.setVerbose(false);
    return s;
  }

  @Test
  void featureSelection() {
    assertAll(this::masks, this::existing, this::fingerprints);
  }

  void masks() {
    for (int i = 0; i < 128; i++) {
      for (int j = 0; j < 128; j++) {
        if (i == j) continue;
        long[][] rows = new long[3][2];
        rows[0][i / 64] = 1L << (i % 64);
        rows[1][j / 64] = 1L << (j % 64);
        rows[2][i / 64] |= rows[0][i / 64];
        rows[2][j / 64] |= rows[1][j / 64];
        // The union is the only row similar to both other rows.
        boolean collapse = PIN && i / 64 == j / 64 && i % 64 >= 31 && j % 64 >= 31;
        assertEquals(collapse ? 0 : 2, fresh().select(rows, 1)[0]);
      }
    }
  }

  void existing() {
    for (boolean batch : new boolean[] {true, false}) {
      for (int position = 0; position < 64; position++) {
        long x = 1L << position;
        long other = (position == 0 ? 2 : 1);
        var s = fresh();
        long[][] seed = {{x}};
        if (batch) s.setExistingSet(seed);
        else {
          s.initializeExistingSet(64);
          s.addToExistingSet(seed[0]);
        }
        long[][] candidates = {{x}, {other}};
        assertEquals(PIN ? 0 : 1, s.select(candidates, 1)[0]);
        s.addToExistingSet(new long[] {4});
        assertEquals(PIN ? 4 : x, candidates[0][0]);
        assertEquals(x, seed[0][0]);
      }
    }
    // A previous select initializes the width in the reference.
    var warm = fresh();
    warm.select(new long[][] {{3}}, 1);
    warm.setExistingSet(new long[][] {{1}});
    assertArrayEquals(new int[] {1}, warm.select(new long[][] {{1}, {2}}, 1));
    warm.initializeExistingSet(64);
    assertEquals(PIN ? 0 : 2, warm.select(new long[][] {{1}, {2}, {3}}, 1)[0]);
  }

  static double similarity(long[] a, long[] b) {
    BitSet x = BitSet.valueOf(a), y = BitSet.valueOf(b);
    double denominator = Math.sqrt(x.cardinality() * y.cardinality());
    x.and(y);
    return x.cardinality() / denominator;
  }

  void fingerprints() throws Exception {
    String[] smiles = {
      "CCO",
      "CCC",
      "CCCN",
      "CCN",
      "CCOC",
      "CC(=O)O",
      "CCCCl",
      "CCBr",
      "c1ccccc1",
      "CC(C)C",
      "C1CCCCC1",
      "C1CC1",
      "CCS",
      "COC",
      "CCNC",
      "CN(C)C",
      "c1ccccc1O",
      "CC#N",
      "CO",
      "CC(C)O"
    };
    var handler = new DescriptorHandlerLongFFP512();
    long[][] fp = new long[smiles.length][];
    for (int i = 0; i < fp.length; i++)
      fp[i] = handler.createDescriptor(new SmilesParser().parseMolecule(smiles[i]));
    int tested = 0, misses = 0;
    for (int i = 0; i < fp.length; i++)
      for (int j = i + 1; j < fp.length; j++)
        for (int k = j + 1; k < fp.length; k++) {
          long[][] triple = {fp[i], fp[j], fp[k]};
          double a = similarity(fp[i], fp[j]),
              b = similarity(fp[i], fp[k]),
              c = similarity(fp[j], fp[k]);
          double[] sums = {a + b, a + c, b + c};
          int winner = -1;
          for (int t = 0; t < 3; t++)
            if (sums[t] - Math.max(sums[(t + 1) % 3], sums[(t + 2) % 3]) > 1e-6) winner = t;
          if (winner < 0) continue;
          tested++;
          int actual = fresh().select(triple, 1)[0];
          if (actual != winner) misses++;
          if (!PIN) assertEquals(winner, actual);
        }
    assertEquals(718, tested);
    assertEquals(PIN ? 396 : 0, misses);
  }

  @Test
  void lowFeatures() {
    long[][] rows = {{1}, {2}, {3}, {8}};
    assertArrayEquals(new int[] {2, 3}, fresh().select(rows, 2));
    assertArrayEquals(new int[0], fresh().select(rows, 0));
    int[] all = fresh().select(rows, 10);
    Arrays.sort(all);
    assertArrayEquals(new int[] {0, 1, 2, 3}, all);
    var cancelled = fresh();
    cancelled.setThreadMaster(() -> true);
    assertNull(cancelled.select(rows, 2));
  }
}
