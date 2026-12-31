import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

class UniformGroups {
  private static int orbit(int n, int word) {
    int smallest = word;
    for (int offset = 0; offset < n; offset++) {
      int forward = 0, backward = 0;
      for (int i = 0; i < n; i++) {
        forward |= (word >> ((offset + i) % n) & 1) << i;
        backward |= (1 ^ (word >> ((offset + n - i) % n) & 1)) << i;
      }
      smallest = Math.min(smallest, Math.min(forward, backward));
    }
    return smallest;
  }

  static void check(StereoMolecule m, int n, int type) {
    m.ensureHelperArrays(cHelperCIP);
    int k = 0;
    for (int a = 0; a < m.getAtoms(); a++)
      if (m.getAtomicNo(a) == 6) {
        if (!m.isAtomStereoCenter(a) || m.isAtomParityPseudo(a) || m.getAtomESRType(a) != type)
          throw new AssertionError(
              a + " " + m.getAtomESRType(a) + " expected " + type + " flags " + m.getChirality());
        k++;
      }
    if (k != n
        || m.getStereoCenterCount() != n
        || m.getChirality()
            != (type == cESRTypeAnd
                ? cChiralityRacemic
                : type == cESRTypeOr ? cChiralityUnknownEnantiomer : cChiralityKnownEnantiomer))
      throw new AssertionError(
          n + " count " + m.getStereoCenterCount() + " type " + type + " flag " + m.getChirality());
  }

  public static void main(String[] args) {
    for (int n = 6; n <= 12; n++) {
      int mask = (1 << n) - 1;
      int same = 0, back = 0, num = 0, mut = 0;
      var keys = new HashMap<Integer, String>();
      for (int w = 0; w <= mask; w++) {
        if (orbit(n, w) == orbit(n, w ^ mask)) continue;
        for (int type : new int[] {cESRTypeAnd, cESRTypeOr, 3}) {
          var m = RootedRingTest.build(n, w);
          m.setAtomicNo(1, 9);
          if (type == 3) m.setToRacemate();
          else for (int i = 0; i < n; i++) m.setAtomESR(2 * i, type, 4);
          check(m, n, type == 3 ? 1 : type);
          String id = m.getIDCode();
          int key = 4096 * (type == 3 ? 1 : type) + Math.min(orbit(n, w), orbit(n, w ^ mask));
          if (!keys.containsKey(key) && keys.containsValue(id))
            throw new AssertionError("merged alternatives");
          if (!keys.computeIfAbsent(key, x -> id).equals(id)) same++;
          m.invalidateHelperArrays(cHelperAll);
          check(m, n, type == 3 ? 1 : type);
          if (!id.equals(m.getIDCode())) mut++;
          var decoded = new IDCodeParser().getCompactMolecule(id);
          check(decoded, n, type == 3 ? 1 : type);
          if (!id.equals(decoded.getIDCode())) back++;
          num++;
        }
      }
      if (same + back + mut != 0) throw new AssertionError("relative identity");
      System.out.println(
          n + " " + num + " split " + same + " decode " + back + " invalidate " + mut);
    }
  }
}
