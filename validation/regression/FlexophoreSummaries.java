import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;

class FlexophoreSummaries {
  static String types(MolDistHistViz h) {
    List<String> all = new ArrayList<>();
    for (int i = 0; i < h.getNumPPNodes(); i++) {
      PPNode p = h.getNode(i);
      List<Integer> ids = new ArrayList<>();
      for (int j = 0; j < p.getInteractionTypeCount(); j++) ids.add(p.getInteractionType(j));
      Collections.sort(ids);
      all.add(ids.toString());
    }
    Collections.sort(all);
    return all.toString().replace(" ", "");
  }

  public static void main(String[] args) {
    if (args.length != 1 || !Set.of("pin", "corrected").contains(args[0]))
      throw new IllegalArgumentException("Use pin or corrected");
    int count = 0, failures = 0;
    // Edge masks select near/far. Base-three digits select C, N or O.
    for (int n = 2; n <= 4; n++)
      for (int mask = 0; mask < 1 << (n * (n - 1) / 2); mask++)
        for (int code = 0; code < Math.pow(3, n); code++) {
          count++;
          MolDistHistViz h = new MolDistHistViz(n);
          int k = 0, q = code;
          for (int i = 0; i < n; i++) {
            PPNodeViz p = new PPNodeViz();
            p.add(6 + q % 3);
            q /= 3;
            h.addNode(p);
            for (int j = 0; j < i; j++) {
              byte[] bins = new byte[80];
              bins[(mask & (1 << k++)) == 0 ? 8 : 4] = 100;
              h.setDistHist(i, j, bins);
            }
          }
          h.realize();
          String before = types(h);
          int groups = h.getClusterCenter(4).size();
          try {
            MolDistHistViz result = MolDistHistViz.summarizeAlkaneCluster(h, 4);
            System.out.println(
                n
                    + " "
                    + mask
                    + " "
                    + code
                    + " "
                    + before
                    + " "
                    + groups
                    + " "
                    + types(h)
                    + " "
                    + types(result));
          } catch (ArrayIndexOutOfBoundsException e) {
            StackTraceElement top = e.getStackTrace()[0];
            if (!"pin".equals(args[0])
                || !PPNode.class.getName().equals(top.getClassName())
                || !"setInterActionType".equals(top.getMethodName())) throw e;
            failures++;
            System.out.println(
                n
                    + " "
                    + mask
                    + " "
                    + code
                    + " "
                    + before
                    + " "
                    + groups
                    + " "
                    + types(h)
                    + " EXCEPTION");
          }
        }
    if (count != 5418 || failures != ("pin".equals(args[0]) ? 1502 : 0)) throw new AssertionError();
    System.err.println(count + " cases, " + failures + " failed appends");
  }
}
