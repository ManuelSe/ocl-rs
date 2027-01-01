import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.ReactionCenterMapper;
import java.util.*;

public class VetoDepth {
  static StereoMolecule ions(int n) {
    var side = new StereoMolecule(n, 1);
    for (int i = 0; i < n; i++) side.setAtomCharge(side.addAtom(11), 1);
    side.ensureHelperArrays(Molecule.cHelperRings);
    return side;
  }

  public static void main(String[] args) {
    for (int n : new int[] {2, 3, 4, 7, 16, 63, 128, 511, 1024, 2048}) {
      var r = ions(n);
      var p = ions(n);
      for (int mode = 0; mode < 4; mode++) {
        boolean[][] veto = new boolean[n][];
        for (int i = 0; i < n; i++) {
          if (mode == 1 && i < n - 1) continue;
          veto[i] = new boolean[n];
          Arrays.fill(veto[i], true);
          if (mode != 2) {
            if (i < n - 1 || mode == 3) veto[i][i] = false;
            veto[i][(i + 1) % n] = false;
          }
        }
        int[] a = new int[n], b = new int[n];
        var mapper = new ReactionCenterMapper(r, p, a, b, 0, veto);
        int size = mapper.getMappedAtomCount();
        boolean complete = mode == 2 ? size == 0 : size == n;
        boolean baseline = mode <= 1 && size == n - 1;
        if (!complete && !baseline) throw new AssertionError();
        for (int i = 0; i < n; i++) {
          if (a[i] != (mode == 2 || baseline && i == n - 1 ? 0 : i + 1)) throw new AssertionError();
          int expected = a[i];
          if (complete && mode == 0) expected = i == 0 ? n : i;
          if (complete && mode == 1) {
            if (i == 0) expected = n;
            if (i == n - 1) expected = 1;
          }
          if (b[i] != expected) throw new AssertionError(Arrays.toString(b));
        }
        System.out.println(n + " " + mode + " " + size);
      }
    }
  }
}
