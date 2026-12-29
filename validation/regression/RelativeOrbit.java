import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public final class RelativeOrbit {
  static void check(boolean x) {
    if (!x) throw new AssertionError();
  }

  static int rev(int n, int x) {
    return Integer.reverse(x) >>> (32 - n);
  }

  static int full(int n) {
    return (1 << n) - 1;
  }

  static int orient(int n, int x) {
    return Math.min(x, full(n) ^ rev(n, x));
  }

  // 0 absent, 1 enantiomorphic, 2 diastereomorphic, 3 identical.
  static int arms(int n, int x) {
    if (n % 2 == 0) return 0;
    int half = full(n / 2), diff = (x ^ rev(n, x)) & half;
    return diff == half ? 3 : diff == 0 ? 1 : 2;
  }

  // An unordered pair. The path has only two possible traversal directions.
  static int key(int n, int s, int g) {
    int x = orient(n, s), y = orient(n, s ^ g);
    return Math.min(x, y) * 256 + Math.max(x, y);
  }

  static StereoMolecule chain(int n, int s, int g, int type) {
    var m = new StereoMolecule();
    for (int i = 0; i <= n + 1; i++) {
      int j = m.addAtom(i == 0 || i == n + 1 ? 17 : 6);
      m.setAtomX(j, i);
      m.setAtomY(j, i % 2);
      if (i != 0) m.addBond(i == 1 ? 0 : j - 2, j, 1);
      if (i > 0 && i <= n) {
        int f = m.addAtom(9);
        m.setAtomX(f, i);
        m.setAtomY(f, i % 2);
        // Local determinant for left, F, right and centre is 2*(-1)^(i-1)*z.
        m.setAtomZ(f, (((s >> (i - 1)) ^ i) & 1) == 0 ? 1 : -1);
        m.addBond(j, f, 1);
        if (((g >> (i - 1)) & 1) == 1) m.setAtomESR(j, type, 0);
      }
    }
    return m;
  }

  record State(int s, int g, int type, int sites) {}

  static State read(StereoMolecule m, int n) {
    m.ensureHelperArrays(cHelperNeighbours);
    int left = 0;
    while (m.getAtomicNo(left) != 17) left++;
    int pos = m.getConnAtom(left, 0), s = 0, g = 0, t = 0, sites = 0;
    for (int i = 0; i < n; i++) {
      check(m.getAtomicNo(pos) == 6 && m.getConnAtoms(pos) == 3);
      int f = -1, right = -1;
      for (int j = 0; j < 3; j++) {
        int k = m.getConnAtom(pos, j);
        if (m.getAtomicNo(k) == 9) f = k;
        else if (k != left) right = k;
      }
      check(f >= 0 && right >= 0);
      int parity = m.getAtomParity(pos);
      if (parity == cAtomParity1 || parity == cAtomParity2) {
        sites |= 1 << i;
        if ((parity == cAtomParity1) ^ (left > f) ^ (left > right) ^ (f > right)) s |= 1 << i;
      }
      if (m.getAtomESRType(pos) != cESRTypeAbs) {
        if (g == 0) t = m.getAtomESRType(pos);
        check(t == m.getAtomESRType(pos) && m.getAtomESRGroup(pos) == 0);
        g |= 1 << i;
      }
      left = pos;
      pos = right;
    }
    check(m.getAtomicNo(pos) == 17);
    return new State(s, g, t, sites);
  }

  static State decode(String id, int n) {
    return read(new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(id), n);
  }

  static String id(int n, int s, int g, int t) {
    return new Canonizer(chain(n, s, g, t)).getIDCode();
  }

  // Optional agreement with the independent SMILES run. This is never the chemical oracle.
  static Map<List<Integer>, String> readCapture(String path) throws java.io.IOException {
    Map<List<Integer>, String> codes = new HashMap<>();
    for (String line : java.nio.file.Files.readAllLines(java.nio.file.Path.of(path))) {
      String[] fields = line.split("\\s+");
      if (fields[3].endsWith("Br")) continue;
      int n = Integer.parseInt(fields[0]), g = Integer.parseInt(fields[1]), s = 0;
      int type = fields[2].equals("AND") ? cESRTypeAnd : cESRTypeOr;
      String[] tags = fields[3].split("\\[");
      check(tags.length == n + 1 && fields[5].equals(fields[6]));
      for (int i = 0; i < n; i++) if (tags[i + 1].startsWith("C@@")) s |= 1 << i;
      if (arms(n, s) == 3 || arms(n, s ^ g) == 3) continue;
      check(codes.put(List.of(n, s, g, type), fields[5]) == null);
    }
    check(codes.size() == 9696);
    return codes;
  }

  public static void main(String[] args) throws java.io.IOException {
    var capture = args.length == 2 ? readCapture(args[1]) : null;
    if (args.length == 1 && args[0].equals("mini")) {
      for (int n : new int[] {3, 4}) {
        int g = n == 3 ? 2 : 6;
        for (int t : new int[] {cESRTypeAnd, cESRTypeOr}) {
          String a = id(n, 0, g, t), b = id(n, g, g, t);
          State p = decode(a, n), q = decode(b, n);
          check(p.sites() == full(n) && q.sites() == full(n));
          check(key(n, p.s(), p.g()) == key(n, 0, g) && key(n, q.s(), q.g()) == key(n, 0, g));
          check(!a.equals(id(n, 1, g, t)));
          System.out.printf("n=%d type=%d equal=%b %s %s%n", n, t, a.equals(b), p, q);
        }
      }
      return;
    }
    boolean extended = args.length > 0 && args[0].equals("extended");
    int reorder = 0;
    int total = 0, bad = 0, reverse = 0, different = 0, ambiguous = 0, decodedBad = 0, missing = 0;
    Map<String, Integer> stats = new TreeMap<>();
    for (int t : extended ? new int[] {cESRTypeAnd} : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int n = extended ? 7 : 2; n <= (extended ? 8 : 6); n++) {
        Map<String, Integer> seen = new HashMap<>();
        for (int g = 1; g <= full(n); g++)
          for (int s = 0; s <= full(n); s++) {
            if (arms(n, s) == 3 || arms(n, s ^ g) == 3) continue;
            int k = key(n, s, g);
            int r = full(n) ^ rev(n, s), rg = rev(n, g);
            check(key(n, r, rg) == k && key(n, s ^ g, g) == k);
            var input = chain(n, s, g, t);
            input.ensureHelperArrays(cHelperCIP);
            var a = read(input, n);
            if (a.s() != s || a.g() != g || a.type() != t || a.sites() != full(n)) {
              ambiguous++;
              if (ambiguous < 4) System.out.println("input " + n + " " + s + " " + g + " " + a);
            }
            String x = id(n, s, g, t), y = id(n, s ^ g, g, t), z = id(n, r, rg, t);
            if (capture != null) check(x.equals(capture.get(List.of(n, s, g, t))));
            total++;
            if (!x.equals(z)) reverse++;
            if (!extended) {
              var permuted = chain(n, s, g, t);
              for (int j = 1; j < permuted.getAllAtoms(); j++) permuted.swapAtoms(j, j - 1);
              for (int j = 1; j < permuted.getAllBonds(); j++) permuted.swapBonds(j, j - 1);
              if (!x.equals(new Canonizer(permuted).getIDCode())) reorder++;
            }
            var out = decode(x, n);
            boolean lost = out.sites() != full(n);
            boolean changed =
                !lost && (key(n, out.s(), out.g()) != k || (out.type() != t && out.g() != 0));
            if (changed) decodedBad++;
            if (lost) missing++;
            var old = seen.putIfAbsent(x, k);
            if (old != null && old != k) different++;
            if (!x.equals(y)) {
              if (bad < 4)
                System.out.println(
                    "split " + n + " " + s + " " + g + " " + t + " " + out + " " + decode(y, n));
              bad++;
              String label =
                  arms(n, s)
                      + "->"
                      + arms(n, s ^ g)
                      + (changed ? " changed" : lost ? " missing" : " intact");
              stats.merge(label, 1, Integer::sum);
            }
          }
      }
    // Four centres have no ambiguous middle. Flip the group or just one of its two sites.
    int positive = 0;
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr}) {
      String parent = id(4, 0, 6, t);
      if (parent.equals(id(4, 6, 6, t))) positive++;
      for (int wrong : new int[] {1, 2, 4, 8}) {
        check(key(4, 0, 6) != key(4, wrong, 6));
        check(!parent.equals(id(4, wrong, 6, t)));
      }
    }
    System.out.println(
        "four-site equivalent IDs="
            + positive
            + "/2, distinct controls=8/8, reordered failures="
            + reorder);
    System.out.printf(
        "total=%d inverse=%d reverse=%d collisions=%d input=%d decoded=%d missing=%d %s%n",
        total, bad, reverse, different, ambiguous, decodedBad, missing, stats);
    check(
        reverse == 0
            && reorder == 0
            && different == 0
            && ambiguous == 0
            && decodedBad == 0
            && missing == 0);
    check(total == (extended ? 77712 : 9696));
    if (args.length > 0 && !extended) check(bad == Integer.parseInt(args[0]));
  }
}
