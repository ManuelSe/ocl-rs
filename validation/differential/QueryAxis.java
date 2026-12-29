import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class QueryAxis {
  // F-CH=C=CH-Cl. The left terminal carbon has two drawn heavy neighbors.
  private static final String[] symbol = {"C", "C", "C", "F", "Cl"};
  private static final int[] x = {-1, 0, 1, -2, 2}, y = {0, 0, 0, 1, -1};

  static String draw(boolean v3, int rotate, boolean reverse, int cfg, int sub) {
    var b = new StringBuilder("query axis\n  OCL-RS\n\n");
    if (v3) b.append("  0  0  0  0  1  0            999 V3000\nM  V30 BEGIN CTAB\n"
        + "M  V30 COUNTS 5 4 0 0 1\nM  V30 BEGIN ATOM\n");
    else b.append("  5  4  0  0  1  0  0  0  0  0999 V2000\n");
    var out = new Formatter(b, Locale.ROOT);
    int[] index = new int[5];
    for (int row = 1; row <= 5; row++) {
      int i = (rotate + (reverse ? 5 - row : row - 1)) % 5;
      index[i] = row;
      if (v3) out.format("M  V30 %d %s %d %d 0 %d%s\n", row, symbol[i], x[i], y[i],
          11 + i, i == 0 && sub != 0 ? " SUBST=" + sub : "");
      else out.format("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0%3d  0  0\n",
          (double)x[i], (double)y[i], 0.0, symbol[i], 11 + i);
    }
    if (v3) b.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    int[][] edges = {{0, 1, 2}, {1, 2, 2}, {0, 3, 1}, {2, 4, 1}};
    for (int j = 0; j < 4; j++) {
      int k = reverse ? 3 - j : j;
      int[] e = edges[k];
      int a = index[e[0]], c = index[e[1]];
      int flag = k == 2 ? cfg : 0;
      if (v3) out.format("M  V30 %d %d %d %d%s\n", j + 1, e[2], a, c,
          flag == 0 ? "" : " CFG=" + flag);
      else out.format("%3d%3d%3d%3d  0  0  0\n", a, c, e[2], flag == 2 ? 4 : flag);
    }
    if (v3) b.append("M  V30 END BOND\nM  V30 END CTAB\n");
    else if (sub != 0) out.format("M  SUB  1%4d%4d\n", index[0], sub);
    return b + "M  END\n";
  }

  static final StereoMolecule[] targets = {
      new SmilesParser().parseMolecule("FC=C=CCl"),
      new SmilesParser().parseMolecule("FC(C)=C=CCl"),
      new SmilesParser().parseMolecule("FC=C=C(C)Cl"),
      new SmilesParser().parseMolecule("FC(C)=C=C(C)Cl")
  };

  static int check(MolfileParser parser, String file, int cfg, int sub, int level) {
    var m = new StereoMolecule();
    if (!parser.parse(m, file)) throw new AssertionError("parse");
    m.ensureHelperArrays(level);
    int[] byMap = new int[5];
    for (int a = 0; a < 5; a++) byMap[m.getAtomMapNo(a) - 11] = a;
    if (m.getAllAtoms() != 5 || m.getAllBonds() != 4 || !m.isCentralAlleneAtom(byMap[1]))
      throw new AssertionError("graph");
    boolean stereo = m.getAtomESRType(byMap[1]) == (cfg == 2 ? cESRTypeAnd : cESRTypeAbs);
    boolean query = m.isFragment() == (sub != 0);
    for (int i = 0; i < 5; i++) {
      if (!symbol[i].equals(m.getAtomLabel(byMap[i]))) throw new AssertionError("map");
      long bits = m.getAtomQueryFeatures(byMap[i]) & (cAtomQFNoMoreNeighbours | cAtomQFMoreNeighbours);
      long want = i != 0 || sub == 0 ? 0 : sub == 2 ? cAtomQFNoMoreNeighbours : cAtomQFMoreNeighbours;
      query &= bits == want;
    }
    if (!m.isFragment()) m.setFragment(true);
    for (int i = 0; i < targets.length; i++) {
      var search = new SSSearcher();
      search.setMol(m, targets[i]);
      boolean extraAtLeft = (i & 1) != 0;
      boolean expected = sub == 0 || (sub == 3) == extraAtLeft;
      query &= search.isFragmentInMolecule() == expected;
    }
    return (stereo ? 0 : 1) | (query ? 0 : 2);
  }

  public static void main(String[] args) {
    var parser = new MolfileParser();
    int[] counts = new int[4];
    for (int i = 0; i < 10; i++)
      for (int level : new int[]{cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity})
        for (int cfg : new int[]{2, 1})
          for (int sub : new int[]{2, 3, 0})
            for (boolean v3 : new boolean[]{true, false}) {
              String file = draw(v3, i % 5, i >= 5, cfg, sub);
              int result = check(parser, file, cfg, sub, level);
              if (result != check(new MolfileParser(), file, cfg, sub, level))
                throw new AssertionError("reuse");
              counts[result]++;
            }
    System.out.println(Arrays.toString(counts));
    if (counts[0] != 360) throw new AssertionError("query and axis");
  }
}
