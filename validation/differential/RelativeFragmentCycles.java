import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Contrast raw ESR alternatives with IDCode partitions for meso fragment cycles. */
class RelativeFragmentCycles {
  static int[][] orders(int n) {
    if (n == 2) return new int[][] {{0, 1}, {1, 0}};
    if (n == 4) return new int[][] {{0, 1, 2, 3}, {3, 2, 1, 0}, {1, 2, 3, 0}, {2, 0, 3, 1}};
    return new int[][] {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  }

  static final String[] elements = {"F", "Cl", "Br", "I"};

  static Set<Integer> expected(int n, int key) {
    var result = new TreeSet<Integer>();
    // A group flip toggles adjacent components. Only total parity is invariant.
    for (int mask = 0; mask < 1 << n; mask++)
      if ((Integer.bitCount(mask) & 1) == key) {
        int code = 0;
        for (int j = 0; j < n; j++) if ((mask >> j & 1) != 0) code |= 6 << (4 * j);
        result.add(code);
      }
    return result;
  }

  static Set<Integer> expanded(StereoMolecule m, int n, int type) {
    m.ensureHelperArrays(cHelperNeighbours);
    if (m.getAtoms() != 10 * n || m.getBonds() != 9 * n) throw new AssertionError("skeleton");
    for (int b = 0; b < m.getBonds(); b++)
      if (m.getBondOrder(b) != 1) throw new AssertionError("bond order");
    for (int a = 0; a < m.getAtoms(); a++)
      if (m.getAtomCharge(a) != 0 || m.getAtomMass(a) != 0)
        throw new AssertionError("charge or isotope");
    int bits = 0, components = 0;
    var masks = new TreeMap<Integer, Integer>();
    var seen = new HashSet<Integer>();
    for (int first = 0; first < m.getAtoms(); first++) {
      if (m.getAtomicNo(first) != 6 || m.getConnAtoms(first) != 1 || seen.contains(first)) continue;
      int left = first, a = m.getConnAtom(first, 0), frag = -1;
      seen.add(first);
      for (int i = 0; i < 4; i++) {
        if (!seen.add(a) || m.getAtomicNo(a) != 6 || m.getConnAtoms(a) != 3)
          throw new AssertionError("carbon");
        int hal = -1, right = -1;
        for (int j = 0; j < 3; j++) {
          int other = m.getConnAtom(a, j);
          if (other == left) continue;
          if (m.getAtomicNo(other) == 6) right = other;
          else hal = other;
        }
        if (hal < 0 || right < 0 || !seen.add(hal) || m.getConnAtoms(hal) != 1)
          throw new AssertionError("arm");
        int label =
            switch (m.getAtomicNo(hal)) {
              case 9 -> 0;
              case 17 -> 1;
              case 35 -> 2;
              case 53 -> 3;
              default -> -1;
            };
        if (label < 0 || label >= n || i > 0 && label != frag) throw new AssertionError("element");
        frag = label;
        int p = m.getAtomParity(a);
        if (p != 1 && p != 2) throw new AssertionError("parity " + p);
        int bit = 1 << (4 * frag + i);
        // Translate from ascending atom indices to left, halogen, right, implicit H.
        if ((p == 1) ^ (left > hal) ^ (left > right) ^ (hal > right)) bits |= bit;
        int groupType = m.getAtomESRType(a);
        if (groupType != cESRTypeAbs) {
          if (groupType != type)
            throw new AssertionError("type " + groupType + " instead of " + type);
          masks.merge(m.getAtomESRGroup(a), bit, (x, y) -> x | y);
        }
        left = a;
        a = right;
      }
      if (!seen.add(a) || m.getConnAtoms(a) != 1 || (components & (1 << frag)) != 0)
        throw new AssertionError("end");
      components |= 1 << frag;
    }
    if (components != (1 << n) - 1 || seen.size() != m.getAtoms())
      throw new AssertionError("components");
    var result = new TreeSet<Integer>();
    // Select signs independently on the actual decoded groups.
    for (int selection = 0; selection < 1 << masks.size(); selection++) {
      int all = bits, j = 0;
      for (int mask : masks.values()) if ((selection >> j++ & 1) != 0) all ^= mask;
      int code = 0;
      for (j = 0; j < n; j++) {
        int word = all >> (4 * j) & 15;
        // Flipping the carbon path swaps two neighbours at each centre.
        code |= Math.min(word, 15 ^ (Integer.reverse(word) >>> 28)) << (4 * j);
      }
      result.add(code);
    }
    return result;
  }

  static String chain(int k, int bits) {
    var s = new StringBuilder("C");
    for (int i = 0; i < 4; i++)
      s.append((bits >> Math.min(i, 3 - i) & 1) == 0 ? "[C@H](" : "[C@@H](")
          .append(elements[k])
          .append(")");
    return s.append("C").toString();
  }

  public static void main(String... args) {
    if (args.length != 1 || !Set.of("original", "corrected").contains(args[0]))
      throw new IllegalArgumentException("build mode");
    for (int n = 2; n <= 4; n++)
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
        var seen = new TreeMap<String, Integer>();
        int wrong = 0, bad = 0, drift = 0, collide = 0, number = 0;
        for (int k = 0; k < (1 << (2 * n)); k++) {
          int key = Integer.bitCount(k) % 2;
          for (int[] order : orders(n)) {

            StringJoiner components = new StringJoiner(".");
            for (int j = 0; j < n; j++) components.add(chain(order[j], k >> (2 * order[j])));
            var p = new SmilesParser();
            p.setRandomSeed(19);
            var ref = p.parseMolecule(components.toString());
            var names = new HashSet<String>();
            for (var groups : orders(n)) {

              var m = new StereoMolecule(ref);
              for (int j = 0; j < n; j++)
                for (int i = 0; i < 4; i++) {
                  int gid = (order[j] + Math.min(i, 3 - i)) % n;
                  m.setAtomESR(10 * j + 2 * i + 1, type, groups[gid]);
                }
              m.ensureHelperArrays(cHelperCIP);
              if (!expanded(m, n, type).equals(expected(n, key))) throw new AssertionError("input");
              if (m.getStereoCenterCount() != 4 * n) throw new AssertionError("centres");
              if (k == 0) {
                // Tie the two pairs of the first chain to the same group.
                // Its two local bits can no longer differ in any expansion.
                var damaged = new StereoMolecule(m);
                int innerGroup = m.getAtomESRGroup(3);
                damaged.setAtomESR(1, type, innerGroup);
                damaged.setAtomESR(7, type, innerGroup);
                damaged.ensureHelperArrays(cHelperCIP);
                if (expanded(damaged, n, type).equals(expected(n, key)))
                  throw new AssertionError("lost group constraint went undetected");
              }
              String id = m.getIDCode();
              names.add(id);
              number++;
              var prev = seen.putIfAbsent(id, key);
              if (prev != null && prev != key) collide++;
              var raw = new IDCodeParser(false).getCompactMolecule(id);
              var actual = expanded(raw, n, type);
              if (!actual.equals(expected(n, key))) {
                if (wrong++ == 0)
                  System.out.println("wrong " + k + " " + actual + " vs " + expected(n, key));
              }
              var copy = new IDCodeParser().getCompactMolecule(id);
              if (!id.equals(copy.getIDCode())) drift++;
            }
            if (names.size() > 1) bad++;
          }
        }
        System.out.println(
            n
                + " "
                + type
                + " "
                + number
                + " ids "
                + seen.size()
                + " drift "
                + drift
                + " permutation "
                + bad
                + " collisions "
                + collide
                + " wrong "
                + wrong);
        int expectedIds = args[0].equals("original") ? (1 << n) : 2;
        if (number != (1 << (2 * n)) * orders(n).length * orders(n).length
            || bad + wrong + drift + collide != 0
            || seen.size() != expectedIds
            || !new HashSet<>(seen.values()).equals(Set.of(0, 1)))
          throw new AssertionError("partition");
      }
  }
}
