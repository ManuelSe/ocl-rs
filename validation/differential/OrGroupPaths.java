import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Only atom order, bond order and ESR label names vary within a series. */
public class OrGroupPaths {
  private static final String[] drawings = {
    "I[C@H](Br)[C@H](Cl)CC(O)(C[C@H](F)C)C[C@@H](F)C",
    "I[C@H](CBr)[C@H](Cl)CN(C[C@H](F)C)C[C@@H](F)C",
    "I[C@H](Br)[C@H](Cl)C[C@](O)(C[C@H](F)C)C[C@@H](F)C",
    "I[C@H](Br)[C@H](Cl)C[C@@](O)(C[C@H](F)C)C[C@@H](F)C",
    "I[C@H](Br)[C@H](Cl)CC(=O)N(C[C@H](F)C)C[C@@H](F)C"
  };

  public static void main(String[] args) {
    int split = 0, changed = 0, n = 0;
    for (String sm : drawings) {
      var p = new SmilesParser();
      p.setRandomSeed(337);
      var ref = p.parseMolecule(sm);
      ref.ensureHelperArrays(cHelperCIP);
      var centers = new ArrayList<Integer>();
      for (int i = 0; i < ref.getAtoms(); i++)
        if (ref.getAtomicNo(i) == 6 && ref.getConnAtoms(i) == 3 && ref.getAtomParity(i) != 0)
          centers.add(i);
      if (centers.size() != 4) throw new AssertionError(centers);
      for (int pair = 1; pair <= 3; pair++)
        for (int types = 0; types < 4; types++) {
          Set<String> seen = new TreeSet<>();
          for (int seed = 0; seed < 12; seed++)
            for (int label = 0; label < 2; label++) {
              var m = new StereoMolecule(ref);
              for (int j = 0; j < 4; j++) {
                int g = (j == 0 || j == pair) ? 0 : 1;
                m.setAtomESR(
                    centers.get(j), (types & (1 << g)) == 0 ? cESRTypeOr : cESRTypeAnd, g ^ label);
              }
              ReviewMirrors.permute(m, seed);
              m.ensureHelperArrays(cHelperCIP);
              String id = m.getIDCode();
              seen.add(id);
              String decoded = new IDCodeParser().getCompactMolecule(id).getIDCode();
              if (!id.equals(decoded)) changed++;
              System.out.println(
                  n++ + "\t" + pair + "\t" + types + "\t" + seed + "\t" + label + "\t" + id + "\t"
                      + decoded);
            }
          if (seen.size() != 1) split++;
        }
    }
    System.err.println("rows=" + n + " split=" + split + " changed=" + changed);
    if (args.length == 0 && (split != 0 || changed != 0)) throw new AssertionError();
  }
}
