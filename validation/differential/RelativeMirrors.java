import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Exchange children and reverse the centre marker together to preserve configuration. */
public class RelativeMirrors {
  static String tree(int node, int order, int key, List<Integer> leaves) {
    if (node >= 4) {
      int bit = 1 << (node - 4);
      leaves.add(bit);
      return (key & bit) == 0 ? "[C@H](F)C" : "[C@@H](F)C";
    }
    int swap = (order >> (node - 1)) & 1;
    return (swap == 0 ? "[C@](" : "[C@@](")
        + (node == 1 ? "I" : "Cl")
        + ")(C" + tree(2 * node + swap, order, key, leaves) + ")C"
        + tree(2 * node + 1 - swap, order, key, leaves);
  }

  static StereoMolecule drawing(int type, int mask, int key, int order, int[] names) {
    var leaves = new ArrayList<Integer>();
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(621);
    var m = parser.parseMolecule("Br" + tree(1, order, key, leaves));
    m.ensureHelperArrays(cHelperCIP);
    var centres = new ArrayList<Integer>();
    for (int a = 0; a < m.getAtoms(); a++) {
      if (m.getAtomicNo(a) != 9) continue;
      int centre = m.getConnAtom(a, 0);
      int group = (mask & leaves.get(centres.size())) != 0 ? 0 : 1;
      m.setAtomESR(centre, type, names[group]);
      centres.add(centre);
    }
    if (centres.size() != 4) throw new AssertionError();
    m.invalidateHelperArrays(cHelperCIP);
    m.ensureHelperArrays(cHelperCIP);
    for (int i = 0; i < 4; i++) {
      int atom = centres.get(i);
      if (m.getAtomESRType(atom) != type || m.getAtomParity(atom) < 1 || m.getAtomParity(atom) > 2)
        throw new AssertionError("lost terminal centre");
      for (int j = 0; j < i; j++) {
        boolean same = ((leaves.get(i) & mask) == 0) == ((leaves.get(j) & mask) == 0);
        if (same != (m.getAtomESRGroup(atom) == m.getAtomESRGroup(centres.get(j))))
          throw new AssertionError("changed partition");
      }
    }
    return m;
  }

  public static void main(String[] args) {
    Map<String, String> owners = new HashMap<>();
    Map<String, Set<String>> groups = new TreeMap<>();
    int rows = 0, split = 0, drift = 0, supplied = 0, collision = 0, reordered = 0;
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int mask : new int[] {3, 5, 9})
        for (int key = 0; key < 16; key++) {
          int orbit = Math.min(Math.min(key, key ^ 15), Math.min(key ^ mask, key ^ mask ^ 15));
          String label = type + "/" + mask + "/" + orbit;
          String first = null;
          for (int order = 0; order < 8; order++) {
            String ref = null;
            for (int[] names : new int[][] {{0, 1}, {1, 0}, {4, 17}, {17, 4}}) {
              var m = drawing(type, mask, key, order, names);
              String id = m.getIDCode();
              if (ref == null) ref = id;
              if (first == null) first = id;
              if (!ref.equals(id)) split++;
              if (!first.equals(ref)) reordered++;
              if (!new IDCodeParser().getCompactMolecule(id).getIDCode().equals(id)) drift++;
              String coords = m.getCanonizer().getEncodedCoordinates();
              if (!new IDCodeParser().getCompactMolecule(id, coords).getIDCode().equals(id)) supplied++;
              groups.computeIfAbsent(label, k -> new HashSet<>()).add(id);
              if (!owners.computeIfAbsent(id, k -> label).equals(label)) collision++;
              rows++;
            }
          }
        }
    int divided = (int) groups.values().stream().filter(x -> x.size() != 1).count();
    System.out.printf("rows %d labels %d order %d drift %d supplied %d IDs %d divided %d collisions %d%n",
        rows, split, reordered, drift, supplied, owners.size(), divided, collision);
    if (rows != 3072 || groups.size() != 24 || (args.length == 0 &&
        (split + reordered + drift + supplied + divided + collision != 0 || owners.size() != 24)))
      throw new AssertionError();
  }
}
