import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class TwoMasks {
  static Set<Integer> alternatives(int n, int s, Collection<Integer> masks) {
    var all = new HashSet<Integer>();
    all.add(s);
    for (int group : masks) {
      for (int element : new ArrayList<>(all)) all.add(element ^ group);
    }
    var result = new TreeSet<Integer>();
    for (int x : all) result.add(RelativeOrbit.orient(n, x));
    return result;
  }

  static Set<Integer> decoded(String id, int n, int type) {
    StereoMolecule m = new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(id);
    m.ensureHelperArrays(cHelperNeighbours);
    int left = 0;
    while (m.getAtomicNo(left) != 17) left++;
    int pos = m.getConnAtom(left, 0), s = 0;
    Map<Integer, Integer> groups = new TreeMap<>();
    for (int i = 0; i < n; i++) {
      int f = -1, right = -1;
      for (int j = 0; j < m.getConnAtoms(pos); j++) {
        int v = m.getConnAtom(pos, j);
        if (m.getAtomicNo(v) == 9) f = v;
        else if (v != left) right = v;
      }
      if (f < 0 || right < 0) throw new AssertionError();
      int p = m.getAtomParity(pos);
      if (p != cAtomParity1 && p != cAtomParity2) return Set.of(-1);
      if ((p == cAtomParity1) ^ (left > f) ^ (f > right) ^ (left > right)) s |= 1 << i;
      int t = m.getAtomESRType(pos);
      if (t != cESRTypeAbs) {
        if (t != type) return Set.of(-2);
        groups.merge(m.getAtomESRGroup(pos), 1 << i, (a, b) -> a | b);
      }
      left = pos;
      pos = right;
    }
    return alternatives(n, s, groups.values());
  }

  static String encode(int n, int s, int a, int b, int type) {
    StereoMolecule m = RelativeOrbit.chain(n, s, a, type);
    for (int j = 0; j < n; j++) if ((b & (1 << j)) != 0) m.setAtomESR(2 * j + 1, type, 1);
    return new Canonizer(m).getIDCode();
  }

  static int difference(String one, String two, int bit) {
    return one.equals(two) ? 0 : bit;
  }

  public static void main(String[] args) {
    int total = 0, excluded = 0;
    for (int n = 2; n <= 6; n++)
      for (int t : new int[] {cESRTypeAnd, cESRTypeOr}) {
        int max = RelativeOrbit.full(n);
        Map<String, Set<Integer>> seen = new HashMap<>();
        for (int a = 1; a <= max; a++)
          for (int b = a + 1; b <= max; b++) {
            if ((a & b) != 0) continue;
            String[] ids = new String[max + 1];
            for (int s = 0; s <= max; s++) {
              boolean skip = false;
              for (int inv : new int[] {0, a, b, a ^ b})
                if (RelativeOrbit.arms(n, s ^ inv) == 3) skip = true;
              if (skip) {
                excluded++;
                continue;
              }
              ids[s] = encode(n, s, a, b, t);
            }
            for (int s = 0; s <= max; s++) {
              if (ids[s] == null) continue;
              total++;
              String id = ids[s];
              Set<Integer> expected = alternatives(n, s, List.of(a, b));
              var previous = seen.putIfAbsent(id, expected);
              int errors =
                  difference(id, ids[s ^ a], 1)
                      | difference(id, ids[s ^ b], 2)
                      | difference(id, ids[s ^ a ^ b], 4)
                      | difference(id, encode(n, s, b, a, t), 8)
                      | difference(
                          id,
                          encode(
                              n,
                              max ^ RelativeOrbit.rev(n, s),
                              RelativeOrbit.rev(n, a),
                              RelativeOrbit.rev(n, b),
                              t),
                          16);
              Set<Integer> actual = decoded(id, n, t);
              if (!actual.equals(expected)) errors |= 32;
              if (previous != null && !previous.equals(expected)) errors |= 64;
              System.out.println(
                  n + " " + t + " " + a + " " + b + " " + s + " " + errors + " " + id);
            }
          }
      }
    System.err.println("checked " + total + " excluded " + excluded);
  }
}
