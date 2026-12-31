import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class OutsideGroups {
  static int index(int n, int j, int mode) {
    int start = (mode & 2) == 0 ? (j < n ? 0 : 2 * n + 2) : (j < n ? 6 : 0);
    int i = start + 2 * (j < n ? j : j - n) + 1;
    return i;
  }

  static int at(int n, int i, int mode) {
    return (mode & 4) == 0 ? i : 2 * n + 7 - i;
  }

  static void check(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  static int read(StereoMolecule d, int[] mapping, int n, int mask, int mode, int type) {
    d.ensureHelperArrays(cHelperNeighbours);
    Map<Integer, Integer> flips = new HashMap<>();
    int value = 0;
    for (int j = 0; j < n + 2; j++) {
      int i = index(n, j, mode), a = mapping[at(n, i, mode)];
      int l = mapping[at(n, i - (j == 0 || j == n ? 1 : 2), mode)],
          f = mapping[at(n, i + 1, mode)],
          r = mapping[at(n, i + 2, mode)];
      int p = d.getAtomParity(a);
      if (p != 1 && p != 2) return -1;
      if ((p == 1) ^ (l > f) ^ (l > r) ^ (f > r)) value |= 1 << j;
      if (d.getAtomESRType(a) != cESRTypeAbs) {
        if (d.getAtomESRType(a) != type) return -2;
        flips.merge(d.getAtomESRGroup(a), 1 << j, (x, y) -> x | y);
      }
    }
    Set<Integer> alts = new HashSet<>();
    alts.add(value);
    for (int flip : flips.values()) for (int x : new ArrayList<>(alts)) alts.add(x ^ flip);
    int set = 0, all = (1 << n) - 1;
    for (int word : alts) {
      int first = word & all;
      if ((first & 1) != 0) first ^= all;
      if (first != 0 && first != mask) return -3;
      set |= 1 << ((first == 0 ? 0 : 1) + 2 * (word >> n));
    }
    return set;
  }

  static String marker(int w, int k) {
    return (w & (1 << k)) == 0 ? "[C@H](F)" : "[C@@H](F)";
  }

  public static void main(String[] args) {
    int rows = 0;
    for (int n = 3; n <= 8; n++)
      for (int mask = 2; mask < (1 << n); mask += 2) {
        if (Integer.reverse(mask) >>> (32 - n) != mask) continue;
        for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
          for (int w = 0; w < 16; w++) {
            StringBuilder left = new StringBuilder("Cl");
            for (int i = 0; i < n; i++) left.append(marker(w, mask >> i & 1));
            left.append("Cl");
            String right = "Cl" + marker(w, 2) + marker(w, 3) + "Br";
            for (int mode = 0; mode < 8; mode++) {
              var p = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
              p.setRandomSeed(109);
              var m = p.parseMolecule((mode & 2) == 0 ? left + "." + right : right + "." + left);
              check(m.getAllAtoms() == 2 * n + 8);
              for (int j = 0; j < n + 2; j++)
                m.setAtomESR(
                    index(n, j, mode), t, (mode & 1) ^ (j < n ? mask >> j & 1 : j == n ? 1 : 0));
              if ((mode & 4) != 0) for (int i = 0; i < n + 4; i++) m.swapAtoms(i, at(n, i, mode));
              m.ensureHelperArrays(cHelperCIP);
              String id = m.getIDCode();
              int[] mapping = m.getCanonizer().getGraphIndexes();
              int set =
                  read(
                      new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(id),
                      mapping,
                      n,
                      mask,
                      mode,
                      t);
              boolean stable = id.equals(new IDCodeParser().getCompactMolecule(id).getIDCode());
              System.out.println(
                  n + " " + mask + " " + t + " " + w + " " + mode + " " + set + " " + stable + " "
                      + id);
              rows++;
            }
          }
      }
    check(rows == 5632);
  }
}
