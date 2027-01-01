import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.*;
import java.util.*;

/** Record the mapping arrays without coverage instrumentation. */
public class IonPaths {
  static StereoMolecule side(int n, boolean left) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < n + 2; i++) {
      int index = left ? i : n + 1 - i;
      int atom = m.addAtom(index == 0 ? 6 : index == 1 ? 3 : 11);
      if (index == 0) m.setAtomMass(atom, 13);
      else m.setAtomCharge(atom, 1);
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static int asDigits(int[] arr) {
    int v = 0;
    for (int a : arr) v = v * 10 + a;
    return v;
  }

  public static void main(String[] args) {
    for (int n = 1; n <= 4; n++)
      for (int m = 1; m <= 4; m++) {
        StereoMolecule r = side(n, true), p = side(m, false);
        for (int mask = 0; mask < 1 << (n * m); mask++) {
          int[] a = new int[n + 2], b = new int[m + 2];
          a[0] = b[m + 1] = 1;
          boolean[][] veto = mask == 0 ? null : new boolean[n + 2][];
          if (veto != null)
            for (int i = 0; i < n; i++) {
              int row = mask >>> (m * i);
              if ((mask % 2) == 1 && (row & ((1 << m) - 1)) == 0) continue;
              veto[i + 2] = new boolean[m + 2];
              for (int j = 0; j < m; j++) veto[i + 2][j] = (row & (1 << j)) != 0;
            }
          if (args.length == 1 && args[0].equals("share") && veto != null)
            for (int i = 2; i < veto.length; i++)
              for (int j = 2; j < i; j++)
                if (Arrays.equals(veto[i], veto[j])) {
                  veto[i] = veto[j];
                  break;
                }
          ReactionCenterMapper c = new ReactionCenterMapper(r, p, a, b, 1, veto);
          int first = asDigits(a), second = asDigits(b);
          float score = c.completeAndScoreMapping();
          if (score != 0
              || first != asDigits(a)
              || second != asDigits(b)
              || score != c.completeAndScoreMapping()) throw new AssertionError();
          System.out.println(
              n + " " + m + " " + mask + " " + c.getMappedAtomCount() + " " + first + " " + second);
        }
      }
  }
}
