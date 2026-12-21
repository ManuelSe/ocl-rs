import static com.actelion.research.chem.descriptor.pharmacophoretree.HungarianAlgorithm.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.SymmetryCorrectedRMSDCalculator;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class AssignmentPanelTest {
  // Enumerate injective maps independently of the row reductions and covering algorithm.
  private static double optimum(double[][] a, int row, int used, boolean max) {
    if (row == a.length) return 0;
    double best = max ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
    for (int col = 0; col < a[row].length; col++) {
      int bit = 1 << col;
      if ((used & bit) != 0) continue;
      double score = a[row][col] + optimum(a, row + 1, used | bit, max);
      best = max ? Math.max(best, score) : Math.min(best, score);
    }
    return best;
  }

  private static double check(double[][] a, boolean max) {
    var saved = Arrays.stream(a).map(double[]::clone).toArray(double[][]::new);
    int[][] pairs = hgAlgorithm(a, max ? "max" : "min");
    assertArrayEquals(saved, a);
    assertEquals(a.length, pairs.length);
    var used = new boolean[a[0].length];
    double score = 0;
    for (int i = 0; i < pairs.length; i++) {
      assertEquals(2, pairs[i].length);
      assertEquals(i, pairs[i][0]);
      int j = pairs[i][1];
      assertTrue(j >= 0 && j < used.length);
      assertFalse(used[j]);
      used[j] = true;
      score += a[i][j];
    }
    assertEquals(optimum(saved, 0, 0, max), score);
    return score;
  }

  @Test
  void exhaustiveSmallMatrices() {
    int cases = 0;
    for (int rows = 1; rows <= 3; rows++)
      for (int cols = rows; cols <= 4; cols++) {
        if (cols == 4 && rows != 3) continue;
        int base = cols == 4 ? 2 : 3;
        int total = 1;
        for (int i = 0; i < rows * cols; i++) total *= base;
        for (int code = 0; code < total; code++) {
          int n = code;
          double[][] a = new double[rows][cols];
          for (var row : a)
            for (int j = 0; j < cols; j++) {
              row[j] = (n % base) * 0.5;
              n /= base;
            }
          assertTrue(check(a, false) <= check(a, true));
          cases++;
        }
      }
    assertEquals(24628, cases);
  }

  @Test
  void transformationsAndOwnership() {
    var rng = new Random(71333);
    for (int rows = 1; rows <= 5; rows++)
      for (int cols = rows; cols <= 7; cols++) {
        var a = new double[rows][cols];
        var b = new double[rows][cols];
        for (int i = 0; i < rows; i++)
          for (int j = 0; j < cols; j++) {
            a[i][j] = rng.nextInt(65) / 64.0;
            b[rows - 1 - i][cols - 1 - j] = 2 * a[i][j] + i;
          }
        for (boolean max : new boolean[] {false, true}) {
          double score = check(a, max);
          assertEquals(2 * score + rows * (rows - 1) / 2, check(b, max));
          if (rows == cols) assertEquals(score, check(transpose(a), max));
        }
        var copy = copyOf(a);
        var t = transpose(a);
        assertArrayEquals(a, transpose(t));
        copy[0][0] = -5;
        t[0][0] = -7;
        assertTrue(a[0][0] >= 0);
      }
    // Transpose tall scores and exchange returned indices as in TreeMatcher.
    double[][] scores = {{0, 0.75}, {0.25, 0}, {1, 0.25}};
    int[][] pairs = hgAlgorithm(transpose(scores), "MAX");
    assertArrayEquals(new int[][] {{0, 2}, {1, 0}}, pairs);
    assertEquals(1.75, Arrays.stream(pairs).mapToDouble(p -> scores[p[1]][p[0]]).sum());
  }

  @Test
  void augmentingPath() {
    double[][] cost = {{0, 0, 3}, {0, 1, 4}};
    int[][] mask = new int[2][3];
    int[] rows = new int[2], cols = new int[3], zero = new int[2];
    assertEquals(3, hg_step2(2, cost, mask, rows, cols));
    assertEquals(4, hg_step3(3, mask, cols));
    assertEquals(0, findStarInCol(mask, 0));
    assertEquals(-1, findPrimeInRow(mask, 0));
    assertArrayEquals(new int[] {0, 1}, findUncoveredZero(zero, cost, rows, cols));
    assertEquals(5, hg_step4(4, cost, mask, rows, cols, zero));
    assertArrayEquals(new int[] {1, 0}, zero);
    assertEquals(1, findPrimeInRow(mask, 0));
    assertEquals(3, hg_step5(5, mask, rows, cols, zero));
    assertArrayEquals(new int[][] {{0, 1, 0}, {1, 0, 0}}, mask);
    assertEquals(7, hg_step3(3, mask, cols));
    assertArrayEquals(new int[] {1, 1, 0}, cols);
    clearCovers(rows, cols);
    assertArrayEquals(new int[3], cols);
    int[][] trial = {{1, 2}, {2, 0}};
    convertPath(trial, new int[][] {{1, 0}, {0, 0}}, 1);
    erasePrimes(trial);
    assertArrayEquals(new int[][] {{0, 0}, {1, 0}}, trial);
  }

  private static void reduction(double shift, double adjustment) {
    double[][] a = {{shift - 2, shift}, {shift - 1, shift}};
    double bound = findLargest(a);
    int[][] mask = new int[2][2];
    int[] rows = new int[2], cols = new int[2], zero = new int[2];
    assertEquals(2, hg_step1(1, a));
    assertArrayEquals(new double[][] {{0, 2}, {0, 1}}, a);
    assertEquals(3, hg_step2(2, a, mask, rows, cols));
    assertEquals(4, hg_step3(3, mask, cols));
    assertEquals(6, hg_step4(4, a, mask, rows, cols, zero));
    assertArrayEquals(new int[] {1, 0}, cols);
    assertEquals(adjustment, findSmallest(a, rows, cols, bound));
    assertEquals(4, hg_step6(6, a, rows, cols, bound));
    assertArrayEquals(new double[][] {{0, 2 - adjustment}, {0, 1 - adjustment}}, a);
    assertEquals(adjustment == 0 ? 6 : 5, hg_step4(4, a, mask, rows, cols, zero));
  }

  @Test
  void signedMinimum() {
    // assignment-001. Bound the loop by calling steps directly on this pin.
    reduction(0, 0);
    reduction(-1, 0);
  }

  @Test
  void shiftedMinimum() {
    reduction(2, 1);
    assertEquals(2, check(new double[][] {{0, 2}, {1, 2}}, false));
    assertEquals(-1, check(new double[][] {{-2, 0}, {-1, 0}}, true));
    // Preserve the fallback when no entries are uncovered.
    assertEquals(9, findSmallest(new double[][] {{2}}, new int[] {1}, new int[] {0}, 9));
  }

  @Test
  void equivalentFluorines() {
    var mol = new SmilesParser().parseMolecule("C(F)(F)(F)F");
    var first = new Conformer(mol);
    var second = new Conformer(mol);
    first.getCoordinates(0).set(0, 0, 0);
    second.getCoordinates(0).set(0, 0, 1);
    int[][] corners = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
    for (int i = 0; i < 4; i++) {
      var p = corners[i];
      first.getCoordinates(i + 1).set(p[0], p[1], p[2]);
    }
    for (int shift = 0; shift < 4; shift++) {
      for (int i = 0; i < 4; i++) {
        var p = corners[(i + shift) % 4];
        second.getCoordinates(i + 1).set(p[0], p[1], p[2] + 0.5);
      }
      // Each F has a distinct nearest F. Carbon cannot be exchanged with F.
      assertEquals(
          Math.sqrt((1 + 4 * 0.25) / 5),
          new SymmetryCorrectedRMSDCalculator(first, second).calculate());
    }
  }

  private static int feature(int index, int arms, int shift) {
    return index == 0 ? 0 : 1 + (index - 1 + shift) % arms;
  }

  private static PharmacophoreTree star(int arms, int shift) {
    var nodes = new ArrayList<PharmacophoreNode>();
    var edges = new ArrayList<int[]>();
    for (int i = 0; i <= arms; i++) {
      int[] flags = new int[6];
      flags[feature(i, arms, shift)] = 1;
      nodes.add(new PharmacophoreNode(List.of(i), flags, List.of(1.0), List.of(1.0), 0));
      if (i > 0) edges.add(new int[] {0, i});
    }
    return new PharmacophoreTree(nodes, edges);
  }

  private static int weight(int mask) {
    return 3 * Integer.bitCount(mask & 15) + Integer.bitCount(mask & 48);
  }

  @Test
  void starMatching() {
    // Each feature occurs at most once on either side, so use set intersections.
    for (int left = 3; left <= 5; left++)
      for (int right = 3; right <= 5; right++)
        for (int shift = 0; shift < right; shift++) {
          var matcher = new TreeMatcher(star(left, 0), star(right, shift));
          var solution = matcher.matchSearch();
          int[] seen = {0, 0};
          double sum = 0;
          for (var part : solution.getMatches()) {
            int[][] pair = part.getMatch();
            int[] sets = {0, 0};
            for (int side = 0; side < 2; side++)
              for (int i : pair[side]) {
                int arms = side == 0 ? left : right;
                assertTrue(i >= 0 && i <= arms);
                int bit = 1 << feature(i, arms, side == 0 ? 0 : shift);
                assertEquals(0, seen[side] & bit);
                seen[side] |= bit;
                sets[side] |= bit;
              }
            int x = pair[0].length, y = pair[1].length;
            assertTrue(x + y > 0);
            assertArrayEquals(new double[] {x, y}, part.getSizes());
            double similarity = 0;
            if (Math.max(x, y) <= 2 * Math.min(x, y)) {
              double overlap =
                  2.0 * weight(sets[0] & sets[1]) / (weight(sets[0]) + weight(sets[1]));
              similarity = 0.7 * overlap + 0.3 * (2.0 * Math.min(x, y) / (x + y));
            }
            assertEquals(similarity, part.getSim(), 2e-15);
            sum += (x + y) * similarity;
          }
          assertArrayEquals(new int[] {(1 << (left + 1)) - 1, (1 << (right + 1)) - 1}, seen);
          assertEquals(left + 1, solution.getSize1());
          assertEquals(right + 1, solution.getSize2());
          assertEquals(sum / (left + right + 2), solution.getSim(), 2e-15);
          if (left == right) assertEquals(1.0, solution.getSim());
          else assertTrue(solution.getSim() < 1.0);
        }
  }
}
