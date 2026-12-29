import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class ReviewMirrors {
  static String tree(int start, int span, int key) {
    if (span == 1) return (key & (1 << start)) == 0 ? "[C@H](F)C" : "[C@@H](F)C";
    return "[C@]("
        + (span == 4 ? "I" : "Cl")
        + ")(C"
        + tree(start, span / 2, key)
        + ")C"
        + tree(start + span / 2, span / 2, key);
  }

  static String prefix(String kind) {
    return switch (kind) {
      case "bromo" -> "Br";
      case "nitrophenyl" -> "O=[N+]([O-])c1ccc(cc1)";
      case "unknown" -> "FC(Br)";
      default -> "F[C@H](Br)";
    };
  }

  static StereoMolecule drawing(String kind, int key) {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(621);
    String a = (key & 1) == 0 ? "@" : "@@", b = (key & 2) == 0 ? "@" : "@@";
    var mol =
        parser.parseMolecule(
            switch (kind) {
              case "tartrate" -> "O=C(O)[C" + a + "H](O)[C" + b + "H](O)C(=O)O";
              case "cyclopropane" -> "Cl[C" + a + "H]1[C" + b + "H](Cl)C1";
              default -> prefix(kind) + tree(0, 8, key);
            });
    if (kind.equals("and") || kind.equals("or")) {
      mol.setAtomESR(1, kind.equals("and") ? cESRTypeAnd : cESRTypeOr, 0);
      mol.invalidateHelperArrays(cHelperCIP);
    }
    return mol;
  }

  static void permute(StereoMolecule m, int seed) {
    if (seed == 0) return;
    var random = new Random(seed);
    if (seed % 3 != 1)
      for (int i = m.getAllAtoms() - 1; i > 0; i--) m.swapAtoms(i, random.nextInt(i + 1));
    if (seed % 3 != 2)
      for (int i = m.getAllBonds() - 1; i > 0; i--) m.swapBonds(i, random.nextInt(i + 1));
  }

  // Mirror every terminal hand, then reverse each ordered pair of branches.
  static int mirror(int key) {
    return Integer.reverse(~key) >>> 24;
  }

  static int group(StereoMolecule m, int type) {
    int n = 0;
    for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomESRType(i) == type) n++;
    return n;
  }

  static int unknown(StereoMolecule m) {
    int n = 0;
    for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomParity(i) == cAtomParityUnknown) n++;
    return n;
  }

  public static void main(String[] args) {
    int failures = 0;
    System.out.println("family\tkey\tseed\tproblems\tidcode");
    for (String kind :
        List.of(
            "bromo",
            "nitrophenyl",
            "defined",
            "unknown",
            "and",
            "or",
            "tartrate",
            "cyclopropane")) {
      var codes = new HashMap<String, Integer>();
      var counts = new TreeMap<String, Integer>();
      boolean small = kind.equals("tartrate") || kind.equals("cyclopropane");
      for (int key = 0; key < (small ? 4 : 256); key++) {
        if (!small && key != mirror(key) && key != 0 && key != 255) continue;
        boolean meso =
            small ? (kind.equals("tartrate") == (key == 0 || key == 3)) : mirror(key) == key;
        int identity = small && meso ? -1 : key;
        var orig = drawing(kind, key);
        String first = null;
        for (int seed = 0; seed < 16; seed++) {
          var problems = new ArrayList<String>();
          var m = new StereoMolecule(orig);
          permute(m, seed);
          m.ensureHelperArrays(cHelperCIP);
          String code = m.getIDCode();
          if (first == null) first = code;
          if (!code.equals(first)) problems.add("split");
          var old = codes.putIfAbsent(code, identity);
          if (old != null && old != identity) problems.add("collision");
          var copy = new IDCodeParser().getCompactMolecule(code);
          copy.ensureHelperArrays(cHelperCIP);
          for (var item : List.of(m, copy)) {
            String step = item == m ? "source" : "decoded";
            if (group(item, cESRTypeAnd) != (kind.equals("and") ? 1 : 0)
                || group(item, cESRTypeOr) != (kind.equals("or") ? 1 : 0))
              problems.add(step + "-groups");
            if (unknown(item) != (kind.equals("unknown") ? 1 : 0)) problems.add(step + "-unknown");
            if (kind.equals("and") || kind.equals("or") || kind.equals("unknown")) {
              for (int i = 0; i < item.getAtoms(); i++)
                if (item.getAtomicNo(i) == 35) {
                  int root = item.getConnAtom(i, 0);
                  if (kind.equals("unknown")
                      ? item.getAtomParity(root) != cAtomParityUnknown
                      : item.getAtomESRType(root)
                          != (kind.equals("and") ? cESRTypeAnd : cESRTypeOr))
                    problems.add(step + "-location");
                }
            }
            if (small
                || kind.equals("bromo")
                || kind.equals("nitrophenyl")
                || kind.equals("defined")) {
              int expected =
                  !kind.equals("defined") && meso ? cChiralityMeso | 1 : cChiralityKnownEnantiomer;
              if (item.getChirality() != expected) problems.add(step + "-chirality");
            }
          }
          if (!copy.getIDCode().equals(code)) problems.add("unstable");
          if (!problems.isEmpty()) failures++;
          for (var x : problems) counts.merge(x, 1, Integer::sum);
          System.out.println(
              kind + "\t" + key + "\t" + seed + "\t" + String.join(",", problems) + "\t" + code);
        }
      }
      if (codes.size() != (small ? 3 : 18)) {
        counts.put("distinct-count", 1);
        failures++;
      }
      System.err.println(kind + " " + codes.size() + " " + counts);
    }
    if (failures > 0) throw new AssertionError(failures);
  }
}
