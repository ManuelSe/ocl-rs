import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Two relative groups exchanged by reversing a fluorinated carbon chain. */
public class RelativeGroupChains {
  static int representative(int n, int key, int mask) {
    int all = (1 << n) - 1;
    int least = all;
    for (int flip : new int[] {0, mask, all ^ mask, all}) {
      int q = key ^ flip;
      least = Math.min(least, Math.min(q, Integer.reverse(q) >>> (32 - n)));
    }
    return least;
  }

  public static void main(String[] args) {
    int bad = 0;
    for (int n : new int[] {4, 6, 8})
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
        int split = 0,
            unstable = 0,
            missing = 0,
            collisions = 0,
            partitions = 0,
            cases = 0,
            classes = 0;
        int all = (1 << n) - 1;
        for (int mask = 1; mask <= all; mask += 2) {
          if ((Integer.reverse(mask) >>> (32 - n)) != (all ^ mask)) continue;
          partitions++;
          Map<String, Integer> ids = new HashMap<>();
          Set<Integer> keys = new HashSet<>();
          for (int k = 0; k <= all; k++) {
            var smiles = new StringBuilder("C");
            for (int j = 0; j < n; j++) smiles.append((k >> j & 1) == 0 ? "[C@H](F)" : "[C@@H](F)");
            var p = new SmilesParser();
            p.setRandomSeed(19);
            var ref = p.parseMolecule(smiles.append('C').toString());
            int key = representative(n, k, mask);
            keys.add(key);
            String first = null;
            for (int g = 0; g <= 1; g++) {
              cases++;
              var m = new StereoMolecule(ref);
              for (int i = 0; i < n; i++) m.setAtomESR(2 * i + 1, type, g ^ (mask >> i & 1));
              m.ensureHelperArrays(cHelperCIP);
              String id = m.getIDCode();
              if (g == 0) first = id;
              else if (!id.equals(first)) split++;
              var decoded = new IDCodeParser().getCompactMolecule(id);
              if (!id.equals(decoded.getIDCode())) unstable++;
              if (decoded.getStereoCenterCount() != n) missing++;
              Integer prior = ids.putIfAbsent(id, key);
              if (prior != null && prior != key) collisions++;
            }
          }
          int hands = 1 << (n / 2 - 1);
          if (keys.size() != hands * (hands + 1) / 2) throw new AssertionError(keys);
          if (ids.size() != keys.size()) bad++;
          classes += ids.size();
        }
        System.out.printf(
            "%d %d partitions=%d rows=%d classes=%d split=%d changed=%d missing=%d collisions=%d%n",
            n, type, partitions, cases, classes, split, unstable, missing, collisions);
        bad += split + unstable + missing + collisions;
      }
    if (args.length == 0 && bad != 0) throw new AssertionError(bad);
  }
}
