import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;

public class AxisWarm {
  public static void main(String[] args) {
    for (int n = 2; n <= 4; n++)
      for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
        for (int mode : new int[] {0, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS})
          for (int seed : new int[] {11, 7})
            for (int mask = 0; mask < (1 << n); mask++)
              for (boolean sep : new boolean[] {false, true}) {
                StereoMolecule m = RepeatedAxes.draw(n, mask, seed, t, sep ? -1 : 0, false);
                String id = new Canonizer(m, mode).getIDCode();
                for (int helper : new int[] {cHelperCIP, cHelperAll}) {
                  m.ensureHelperArrays(helper);
                  String w = new Canonizer(m, mode).getIDCode();
                  if (!id.equals(w))
                    System.out.printf(
                        "n=%d type=%d mode=%d sep=%b mask=%d warm=%d%n",
                        n, t, mode, sep, mask, helper);
                }
              }
  }
}
