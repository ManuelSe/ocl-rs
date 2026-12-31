import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class PendingProbe {
  static int n, type, full;

  static int reflect(int word) {
    return full ^ (Integer.reverse(word) >>> (32 - n));
  }

  static int orient(int word) {
    return Math.min(word, reflect(word));
  }

  static Set<Integer> alternatives(int word, Collection<Integer> flips) {
    Set<Integer> all = new HashSet<>();
    all.add(word);
    for (int mask : flips) for (int old : new ArrayList<>(all)) all.add(old ^ mask);
    Set<Integer> classes = new TreeSet<>();
    for (int a : all) {
      if ((a ^ reflect(a)) == (1 << (n / 2))) return null;
      classes.add(orient(a));
    }
    return classes;
  }

  static StereoMolecule chain(int word, int ga, int gb, int unknown, int seed) {
    var m = new StereoMolecule();
    for (int i = 0; i < n + 2; i++) {
      int c = m.addAtom(i == 0 || i == n + 1 ? 17 : 6);
      m.setAtomX(c, i);
      m.setAtomY(c, (i % 2) * 0.6);
      if (i > 0) m.addBond(c - 1, c, cBondTypeSingle);
    }
    for (int i = 1; i <= n; i++) {
      int f = m.addAtom(9), b = 1 << (i - 1);
      m.setAtomX(f, i);
      m.setAtomY(f, i % 2 == 1 ? 1.8 : -1.2);
      m.addBond(
          i,
          f,
          (unknown & b) != 0
              ? cBondTypeSingle
              : ((word & b) != 0) ^ (i % 2 == 1) ? cBondTypeUp : cBondTypeDown);
      if ((b & ga) != 0) m.setAtomESR(i, type, (seed & 1));
      if ((b & gb) != 0) m.setAtomESR(i, type, 1 ^ (seed & 1));
    }
    if (seed != 0) {
      Random rnd = new Random(seed);
      for (int i = m.getAllAtoms() - 1; i > 0; i--) m.swapAtoms(i, rnd.nextInt(i + 1));
    }
    return m;
  }

  static String id(int w, int a, int b, int u, int seed) {
    return new Canonizer(chain(w, a, b, u, seed)).getIDCode();
  }

  static Set<Integer> read(String key) {
    var d = new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(key);
    d.ensureHelperArrays(cHelperNeighbours);
    int start = 0;
    while (d.getAtomicNo(start) != 17) start++;
    int x = d.getConnAtom(start, 0), flags = 0;
    Map<Integer, Integer> flips = new HashMap<>();
    for (int i = 0; i < n; i++) {
      int end = -1, f = -1;
      for (int k = 0; k < 3; k++) {
        int y = d.getConnAtom(x, k);
        if (y == start) continue;
        if (d.getAtomicNo(y) == 9) f = y;
        else end = y;
      }
      if (end < 0 || f < 0) throw new AssertionError();
      int p = d.getAtomParity(x);
      if (p == 1 || p == 2) {
        if ((p == 1) ^ (start > f) ^ (start > end) ^ (f > end)) flags |= 1 << i;
        if (d.getAtomESRType(x) != cESRTypeAbs) {
          if (d.getAtomESRType(x) != type) return Set.of(-1);
          flips.merge(d.getAtomESRGroup(x), 1 << i, (a, b) -> a | b);
        }
      } else flips.put(100 + i, 1 << i);
      start = x;
      x = end;
    }
    return alternatives(flags, flips.values());
  }

  public static void main(String[] args) {
    for (n = 5; n <= 9; n += 2) {
      full = (1 << n) - 1;
      for (type = 1; type <= 2; type++) {
        Map<String, Set<Integer>> seen = new HashMap<>();
        for (int w = 0; w <= full; w++)
          for (int pos = -2; pos < 2 * n; pos++) {
            int u = pos >= 0 && pos < n ? 1 << pos : 0;
            int b = pos >= n ? 1 << (pos - n) : 0;
            int a = pos == -2 ? 0 : full ^ u ^ b;
            if ((w & u) != 0) continue;
            var expected = alternatives(w, List.of(a, b, u));
            if (expected == null) continue;
            String k = id(w, a, b, u, 0);
            int err = 0;
            if (!k.equals(id(w ^ a, a, b, u, 0))) err |= 1;
            if (!k.equals(id(w ^ b, a, b, u, 0))) err |= 2;
            if (!k.equals(id(w, a, b, u, 95))) err |= 4;
            if (!k.equals(id(w, a, b, u, 24))) err |= 8;
            if (!k.equals(new IDCodeParser().getCompactMolecule(k).getIDCode())) err |= 16;
            if (!expected.equals(read(k))) err |= 32;
            if (!expected.equals(seen.computeIfAbsent(k, t -> expected))) err |= 64;
            System.out.println(n + " " + type + " " + w + " " + pos + " " + err + " " + k);
          }
      }
    }
  }
}
