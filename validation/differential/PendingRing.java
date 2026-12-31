import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class PendingRing {
  static int n, type, full;

  static int rev(int w) {
    int t = 0;
    for (int i = 0; i < n; i++) t |= ((w >> i) & 1) << ((n - i) % n);
    return t;
  }

  static Set<Integer> alternatives(int word, Collection<Integer> flips) {
    Set<Integer> all = new HashSet<>();
    all.add(word);
    for (int mask : flips) for (int old : new ArrayList<>(all)) all.add(old ^ mask);
    Set<Integer> classes = new TreeSet<>();
    for (int a : all) classes.add(Math.min(a, full ^ rev(a)));
    return classes;
  }

  static String id(int word, int ga, int gb, int unknown, int seed) {
    var m = new StereoMolecule();
    double r = 0.75 / Math.sin(Math.PI / n);
    for (int i = 0; i < n; i++) {
      int c = m.addAtom(6), f = m.addAtom(i == 0 ? 17 : 9), b = 1 << i;
      double t = Math.PI * 2 * i / n;
      m.getAtomCoordinates(c).set(r * Math.cos(t), r * Math.sin(t), 0);
      m.getAtomCoordinates(f).set((r + 1.2) * Math.cos(t), (r + 1.2) * Math.sin(t), 0);
      m.addBond(
          c,
          f,
          (unknown & b) != 0 ? cBondTypeSingle : (word & b) != 0 ? cBondTypeUp : cBondTypeDown);
      if ((b & ga) != 0) m.setAtomESR(c, type, (seed & 1));
      if ((b & gb) != 0) m.setAtomESR(c, type, 1 ^ (seed & 1));
    }
    for (int i = 0; i < n; i++) m.addBond(2 * i, 2 * ((i + 1) % n));
    if (seed != 0) {
      Random rnd = new Random(seed);
      for (int i = m.getAllAtoms() - 1; i > 0; i--) m.swapAtoms(i, rnd.nextInt(i + 1));
    }
    return new Canonizer(m).getIDCode();
  }

  static Set<Integer> read(String key) {
    var d = new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(key);
    d.ensureHelperArrays(cHelperNeighbours);
    int cl = 0;
    while (d.getAtomicNo(cl) != 17) cl++;
    int x = d.getConnAtom(cl, 0), flags = 0, start = -1;
    for (int j = 0; j < 3; j++) if (d.getConnAtom(x, j) != cl) start = d.getConnAtom(x, j);
    int left = start;
    Map<Integer, Integer> flips = new HashMap<>();
    for (int i = 0; i < n; i++) {
      int end = -1, f = -1;
      for (int k = 0; k < 3; k++) {
        int y = d.getConnAtom(x, k);
        if (y == left) continue;
        if (d.getAtomicNo(y) != 6) f = y;
        else end = y;
      }
      if (end < 0 || f < 0) throw new AssertionError();
      int p = d.getAtomParity(x);
      if (p == 1 || p == 2) {
        if ((p == 1) ^ (left > f) ^ (left > end) ^ (f > end)) flags |= 1 << i;
        if (d.getAtomESRType(x) != cESRTypeAbs) {
          if (d.getAtomESRType(x) != type) return Set.of(-1);
          flips.merge(d.getAtomESRGroup(x), 1 << i, (a, b) -> a | b);
        }
      } else flips.put(100 + i, 1 << i);
      left = x;
      x = end;
    }
    return alternatives(flags, flips.values());
  }

  public static void main(String[] args) {
    for (n = 3; n <= 8; n++) {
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
