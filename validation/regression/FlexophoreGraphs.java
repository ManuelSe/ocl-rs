import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;

class FlexophoreGraphs {
  public static void main(String[] args) {
    if (args.length != 1 || !(args[0].equals("pin") || args[0].equals("corrected")))
      throw new IllegalArgumentException("Use pin or corrected");
    boolean fixed = args[0].equals("corrected");
    int total = 0, missed = 0, centres = 0;
    for (int n = 2; n <= 6; n++) {
      int k = n * (n - 1) / 2;
      for (int mask = 0; mask < (1 << k); mask++) {
        DistHist h = new DistHist(n);
        int[] groups = new int[n], scores = new int[n];
        for (int i = 0; i < n; i++) groups[i] = 1 << i;
        int index = 0;
        for (int i = 1; i < n; i++)
          for (int j = 0; j < i; j++) {
            byte[] bits = new byte[80];
            int d = (mask & (1 << index++)) != 0 ? 1 + (i + j) % 4 : 6;
            bits[d] = 100;
            h.setDistHist(i, j, bits);
            if (d <= 4) {
              groups[i] |= 1 << j;
              groups[j] |= 1 << i;
              scores[i] += d * d;
              scores[j] += d * d;
            }
          }
        // Independent groups are closed neighbourhoods with at least two members.
        Map<Integer, Integer> best = new LinkedHashMap<>();
        for (int i = 0; i < n; i++) if (scores[i] > 0) best.merge(groups[i], scores[i], Math::min);
        List<ClusterNode> actual = h.getClusterCenter(4);
        for (ClusterNode c : actual) {
          int i = c.getIndexCenter(), key = 1 << i;
          for (int m : c.getClusterMember()) key |= 1 << m;
          if (Integer.bitCount(key) != c.getClusterMember().size() + 1
              || key != groups[i]
              || best.remove(key) != scores[i]
              || c.getRMSD() != scores[i]) throw new AssertionError();
        }
        if (best.size() > 1) throw new AssertionError();
        if (!best.isEmpty()) missed++;
        if (fixed && !best.isEmpty()) throw new AssertionError();
        total++;
        centres += actual.size();
        System.out.printf("%d %d", n, mask);
        for (ClusterNode c : actual) System.out.print(" " + c.getIndexCenter());
        System.out.println();
      }
    }
    if (total != 33866 || missed != (fixed ? 0 : 32278) || centres != (fixed ? 180703 : 148425))
      throw new AssertionError();
    System.err.println(total + " cases " + missed + " missing " + centres + " centres");
  }
}
