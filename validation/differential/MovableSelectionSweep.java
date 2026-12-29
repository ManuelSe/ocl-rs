import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.getFragmentMatches;

import com.actelion.research.chem.Molecule3D;
import java.util.Arrays;

class MovableSelectionSweep {
  private static int[] labels(Molecule3D m) {
    int[] ids = new int[m.getAllAtoms()];
    for (int a = 0; a < ids.length; a++) ids[a] = m.getAtomMapNo(a);
    return ids;
  }

  private static int site(Molecule3D m, int label) {
    for (int a = 0; a < m.getAllAtoms(); a++) if (m.getAtomMapNo(a) == label) return a;
    throw new AssertionError(label);
  }

  private static void add(Molecule3D target, int site, int flags) {
    var donor = new Molecule3D();
    int a = donor.addAtom(site == 0 ? 7 : 8);
    donor.setAtomMapNo(a, site + 1, false);
    donor.setAtomFlags(a, (flags & (1 << site)) != 0 ? RIGID : LIGAND);
    donor.copyAtom(target, a, 0, 0);
  }

  public static void main(String[] args) {
    var q = new Molecule3D();
    q.addBond(q.addAtom(7), q.addAtom(8), cBondTypeSingle);
    q.ensureHelperArrays(cHelperNeighbours);
    for (int warm = 0; warm < 2; warm++)
      for (int order : new int[] {12, 21, 102, 120, 201, 210})
        for (int flags = 0; flags < 8; flags++)
          for (int oxygen : new int[] {1, 2})
            for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
              var m = new Molecule3D();
              add(m, order / 100, flags);
              add(m, order / 10 % 10, flags);
              if (warm == 1) m.getNMovables();
              add(m, order % 10, flags);
              m.addBond(site(m, 1), site(m, oxygen + 1), cBondTypeSingle);
              m.ensureHelperArrays(level);
              int[] before = labels(m);
              var hits = getFragmentMatches(q, m);
              boolean expected = (flags & (1 | (1 << oxygen))) == 0;
              String status =
                  hits.isEmpty() ? (expected ? "miss" : "ok") : (!expected ? "false-hit" : "ok");
              if (hits.size() > 1) status = "extra";
              if (hits.size() == 1) {
                int[] pair = hits.getFirst();
                if (m.getAtomMapNo(pair[0]) != 1 || m.getAtomMapNo(pair[1]) != oxygen + 1)
                  status = expected ? "wrong-site" : "false-hit";
              }
              System.out.println(
                  warm
                      + " "
                      + order
                      + " "
                      + flags
                      + " "
                      + oxygen
                      + " "
                      + level
                      + " "
                      + status
                      + " "
                      + (Arrays.equals(before, labels(m)) ? "stable" : "reordered"));
            }
  }
}
