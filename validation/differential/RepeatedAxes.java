import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class RepeatedAxes {
  static final String AXIS = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";

  static void need(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  static StereoMolecule draw(int n, int mask, int seed, int type, int split, boolean distinct) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(91);
    String text = AXIS + ("." + AXIS).repeat(n - 1);
    if (distinct) text = text.replaceFirst("Br", "N");
    StereoMolecule m = parser.parseMolecule(text);
    m.ensureHelperArrays(cHelperCIP);
    int[] axes = new int[n];
    int i = 0;
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) {
        axes[i] = b;
        m.setBondParity(b, (mask & (1 << i++)) == 0 ? cBondParityEor1 : cBondParityZor2, false);
        m.setStereoBondFromBondParity(b);
      }
    need(i == n);
    if (seed != 0) {
      Random r = new Random(seed);
      for (int a = m.getAllAtoms() - 1; a > 0; a--) m.swapAtoms(a, r.nextInt(a + 1));
      for (int b = m.getAllBonds() - 1; b > 0; b--) {
        int other = r.nextInt(b + 1);
        m.swapBonds(b, other);
        for (int j = 0; j < n; j++) {
          if (axes[j] == b) axes[j] = other;
          else if (axes[j] == other) axes[j] = b;
        }
      }
    }
    m.invalidateHelperArrays(cHelperBitsStereo);
    m.ensureHelperArrays(cHelperCIP);
    for (int j = 0; j < n; j++) {
      int group = split < 0 ? j : (split == 0 || j < split ? 0 : 1);
      if (type != cESRTypeAbs) m.setBondESR(axes[j], type, seed == 0 ? group : 7 - group);
    }
    return m;
  }

  static int label(StereoMolecule m, int atom) {
    for (int i = 0; i < m.getConnAtoms(atom); i++) {
      int z = m.getAtomicNo(m.getConnAtom(atom, i));
      if (z != 6) return z;
    }
    throw new AssertionError();
  }

  // Record the group and orientation relative to Br (or N) and I on each component.
  static String read(StereoMolecule m, int n, boolean distinct) {
    need(m.getAtoms() == 16 * n && m.getBonds() == 17 * n);
    StringJoiner entries = new StringJoiner(";");
    int[] fragments = new int[m.getAllAtoms()];
    need(m.getFragmentNumbers(fragments, false, true) == n);
    Set<Integer> seen = new HashSet<>();
    int uniques = 0;
    for (int b = 0; b < m.getBonds(); b++)
      if (m.isBINAPChiralityBond(b)) {
        need(seen.add(fragments[m.getBondAtom(0, b)]));
        int p = m.getBondParity(b);
        boolean second = p == cBondParityZor2;
        Set<Integer> labels = new HashSet<>();
        for (int j = 0; j < 2; j++) {
          int a = m.getBondAtom(j, b), other = m.getBondAtom(1 - j, b);
          need(m.getConnAtoms(a) == 3);
          int ref = Integer.MAX_VALUE;
          Set<Integer> pair = new HashSet<>();
          for (int t = 0; t < 3; t++) {
            int c = m.getConnAtom(a, t);
            if (c != other) {
              ref = Math.min(ref, c);
              need(pair.add(label(m, c)));
            }
          }
          need(
              pair.equals(Set.of(53, 9))
                  || pair.equals(Set.of(35, 17))
                  || pair.equals(Set.of(7, 17)));
          labels.addAll(pair);
          int z = label(m, ref);
          if (z == 17 || z == 9) second = !second;
        }
        need(labels.size() == 4 && labels.contains(53) && labels.contains(17));
        int special = labels.contains(7) ? 1 : 0;
        uniques += special;
        int bit = (p == cBondParityEor1 || p == cBondParityZor2) ? (second ? 1 : 0) : -1;
        entries.add(m.getBondESRType(b) + ":" + m.getBondESRGroup(b) + ":" + special + ":" + bit);
      }
    need(seen.size() == n && uniques == (distinct ? 1 : 0));
    return entries.toString();
  }

  static void run(int n, boolean distinct, int type, int split, int mode, int seed, int mask) {
    StereoMolecule m = draw(n, mask, seed, type, split, distinct);
    String input = read(m, n, distinct);
    Canonizer c = new Canonizer(m, mode);
    String id = c.getIDCode();
    StringJoiner row = new StringJoiner("\t");
    for (int x : new int[] {n, distinct ? 1 : 0, type, split, mode, seed, mask}) row.add("" + x);
    row.add(input).add(id);
    for (StereoMolecule copy :
        new StereoMolecule[] {c.getCanMolecule(), new IDCodeParser().getCompactMolecule(id)}) {
      copy.ensureHelperArrays(cHelperCIP);
      row.add(read(copy, n, distinct)).add(new Canonizer(copy, mode).getIDCode());
    }
    System.out.println(row);
  }

  public static void main(String[] args) {
    for (int n = 2; n <= 5; n++)
      for (boolean distinct : new boolean[] {false, true})
        for (int seed : new int[] {0, 11, 32})
          for (int mask = 0; mask < (1 << n); mask++) {
            run(n, distinct, cESRTypeAbs, 0, 0, seed, mask);
            run(n, distinct, cESRTypeOr, 0, 0, seed, mask);
            run(n, distinct, cESRTypeOr, 0, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS, seed, mask);
            for (int split = -1; split < (n == 2 ? 1 : n); split++)
              run(n, distinct, cESRTypeAnd, split, 0, seed, mask);
          }
  }
}
