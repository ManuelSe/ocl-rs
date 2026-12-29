import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.SubStructSearchExhaustiveTreeWalker;
import java.util.*;

/** State transitions across capped, empty, invalid and repeated searches. */
public class WalkerSequences {
  private record Example(
      String key, StereoMolecule query, StereoMolecule target, int count, boolean capped) {}

  private static StereoMolecule carbon(boolean query, int atoms, int block, int level) {
    var m = new StereoMolecule();
    for (int i = 0; i < atoms; i++) {
      m.addAtom(6);
      if (i % block != 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.setFragment(query);
    m.ensureHelperArrays(level);
    return m;
  }

  private static Example run(
      String key, int q, int t, int block, int expected, boolean capped, int level) {
    return new Example(
        key,
        carbon(true, q, key.equals("split") ? 1 : 256, level),
        carbon(false, t, block, level),
        expected,
        capped);
  }

  private static final Map<String, Integer> errors = new TreeMap<>();

  private static void check(boolean ok, String key) {
    if (!ok) errors.merge(key, 1, Integer::sum);
  }

  private static void visit(SubStructSearchExhaustiveTreeWalker w, Example x, boolean queryFirst) {
    var old = w.getMatches();
    String before = old == null ? "" : Arrays.deepToString(old.toArray());
    if (queryFirst) w.setFragment(x.query);
    w.setMolecule(x.target);
    if (!queryFirst) w.setFragment(x.query);
    boolean rejected = false;
    try {
      int count = w.findFragmentInMolecule();
      check(count == x.count, "count/" + x.key);
    } catch (IllegalArgumentException e) {
      rejected = x.key.equals("split") && e.getMessage().contains("connected");
      if (!rejected) throw e;
    } catch (ArrayIndexOutOfBoundsException e) {
      if (!x.key.equals("split") && !x.key.equals("empty")) throw e;
      check(false, "bounds/" + x.key);
    }
    check(rejected == x.key.equals("split"), "rejection/" + x.key);
    check(w.isMaxCapacityMatchListContainerReached() == x.capped, "cap/" + x.key);
    var rows = w.getMatches();
    check(rows != null && rows.size() == Math.max(0, x.count), "rows/" + x.key);
    if (rows != null && rows != old && x.count > 0) {
      var occupied = new BitSet();
      for (int[] match : rows) {
        check(match.length == x.query.getAtoms(), "length");
        for (int i = 0; i < match.length; i++) {
          int atom = match[i];
          check(atom >= 0 && atom < x.target.getAtoms(), "index");
          check(!occupied.get(atom), "overlap/" + x.key);
          occupied.set(atom);
          if (i > 0) check(x.target.getBond(match[i - 1], atom) >= 0, "edge");
        }
      }
    }
    check(rows != old, "old/" + x.key);
    check(old == null || before.equals(Arrays.deepToString(old.toArray())), "mutated result");
  }

  public static void main(String[] args) {
    int sequences = 0;
    for (int level : new int[] {Molecule.cHelperRings, Molecule.cHelperCIP}) {
      var examples =
          List.of(
              run("empty", 0, 3, 3, 0, false, level),
              run("split", 2, 4, 2, -1, false, level),
              run("long", 3, 2, 2, 0, false, level),
              run("noEdges", 2, 2, 1, 0, false, level),
              run("odd", 2, 7, 7, 3, false, level),
              run("single", 1, 1, 1, 1, false, level),
              run("full", 2, 128, 2, 64, false, level),
              run("overflow", 2, 130, 2, 64, true, level),
              run("last", 1, 256, 1, 64, true, level));
      for (var x : examples)
        for (var y : examples)
          for (var z : examples)
            for (boolean first : List.of(true, false)) {
              var w = new SubStructSearchExhaustiveTreeWalker();
              visit(w, x, first);
              visit(w, y, !first);
              visit(w, z, first);
              sequences++;
            }
    }
    System.out.println(sequences + " " + errors);
    if (args.length == 0 && !errors.isEmpty()) throw new AssertionError(errors);
  }
}
