import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.IDCodeParser;
import java.util.HashMap;

/** Standalone companion to NestedStereoTest. Write one row per key and branch order. */
public class NestedMirrorSweep {
  public static void main(String[] args) {
    var ids = new HashMap<String, Integer>();
    int wrong = 0, split = 0, changed = 0, relative = 0;
    System.out.println("key\tmask\tcategory\tcenters\tcode");
    for (int key = 0; key < 256; key++) {
      String first = null;
      int expected =
          NestedStereoTest.inv(3, key) == key ? (cChiralityMeso | 1) : cChiralityKnownEnantiomer;
      int centers = NestedStereoTest.centers(3, key);
      for (int mask = 0; mask < 128; mask++) {
        var m = NestedStereoTest.molecule(3, key, mask);
        m.ensureHelperArrays(cHelperCIP);
        if (m.getStereoCenterCount() != centers || NestedStereoTest.relative(m) != 0)
          throw new AssertionError("input stereo " + key + "/" + mask);
        var code = m.getIDCode();
        if (first == null) first = code;
        if (!first.equals(code)) split++;
        if (m.getChirality() != expected) wrong++;
        Integer owner = ids.putIfAbsent(code, key);
        if (owner != null && owner != key)
          throw new AssertionError("identity collision " + owner + "/" + key);
        if (owner == null) {
          var copy = new IDCodeParser().getCompactMolecule(code);
          copy.ensureHelperArrays(cHelperCIP);
          if (!code.equals(copy.getIDCode())
              || copy.getStereoCenterCount() != centers
              || copy.getChirality() != m.getChirality()) changed++;
          if (NestedStereoTest.relative(copy) != 0) relative++;
        }
        System.out.println(
            key + "\t" + mask + "\t" + m.getChirality() + "\t" + centers + "\t" + code);
      }
    }
    System.err.printf(
        "ids=%d wrong=%d split=%d changed=%d relative=%d%n",
        ids.size(), wrong, split, changed, relative);
  }
}
