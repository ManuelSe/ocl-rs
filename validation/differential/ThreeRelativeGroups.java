import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Derive chain orbits under independent inversion and end exchange. */
public class ThreeRelativeGroups {
  static int[] masks(int code) {
    int[] result = new int[3];
    for (int i = 0; i < 6; i++) {
      result[code % 3] |= 1 << i;
      code /= 3;
    }
    return result;
  }

  static int reverse(int mask) {
    return Integer.reverse(mask) >>> 26;
  }

  static int key(int[] mask, int k, boolean reversible) {
    int best = 63;
    for (int set = 0; set < 8; set++) {
      int bits = k;
      for (int i = 0; i < 3; i++) if ((set & (1 << i)) != 0) bits ^= mask[i];
      best = Math.min(best, bits);
      if (reversible) best = Math.min(best, reverse(bits));
    }
    return best;
  }

  public static void main(String[] args) {
    int series = 0, total = 0, split = 0, collisions = 0, drift = 0, bad = 0;
    for (int code = 0; code < 729; code++) {
      int[] masks = masks(code);
      if (!(masks[0] < masks[1] && masks[1] < masks[2])
          || Arrays.stream(masks).anyMatch(x -> Integer.bitCount(x) != 2)) continue;
      boolean symmetric =
          Arrays.stream(masks).allMatch(x -> Arrays.binarySearch(masks, reverse(x)) >= 0);
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
        series++;
        Set<Integer> orbits = new HashSet<>();
        Map<String, Integer> ids = new HashMap<>();
        for (int k = 0; k < 64; k++) {
          var sm = new StringBuilder("C");
          for (int i = 0; i < 6; i++) sm.append((k >> i & 1) == 0 ? "[C@H](F)" : "[C@@H](F)");
          var p = new SmilesParser();
          p.setRandomSeed(19);
          var ref = p.parseMolecule(sm.append("C").toString());
          int key = key(masks, k, symmetric);
          orbits.add(key);
          Set<String> labels = new HashSet<>();
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) {
              if (a == b) continue;
              int[] names = {a, b, 3 - a - b};
              var m = new StereoMolecule(ref);
              for (int i = 0; i < 6; i++)
                for (int j = 0; j < 3; j++)
                  if ((masks[j] & (1 << i)) != 0) m.setAtomESR(2 * i + 1, type, names[j]);
              m.ensureHelperArrays(cHelperCIP);
              String id = m.getIDCode();
              labels.add(id);
              Integer previous = ids.putIfAbsent(id, key);
              if (previous != null && previous != key) collisions++;
              var copy = new IDCodeParser().getCompactMolecule(id);
              if (!copy.getIDCode().equals(id)) drift++;
              if (copy.getStereoCenterCount() != 6) throw new AssertionError("missing centre");
              total++;
            }
          if (labels.size() != 1) split++;
        }
        if (ids.size() != orbits.size()) bad++;
        System.out.println(
            Arrays.toString(masks) + " " + type + " " + orbits.size() + " " + ids.size());
      }
    }
    if (series != 30 || total != 11520) throw new AssertionError();
    System.out.println(
        "rows "
            + total
            + " wrong counts "
            + bad
            + " label splits "
            + split
            + " collisions "
            + collisions
            + " drift "
            + drift);
    if (args.length == 0 && bad + split + collisions + drift != 0) throw new AssertionError();
  }
}
