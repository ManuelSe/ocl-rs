import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.DockingUtils;
import java.util.*;

public class NitrogenPanel {
  static final String[] CASES = {
    "[n-]1cncc1",
    "N1C=NC=C1",
    "[n-]1cccc1",
    "[nH]1cccc1",
    "C[N-]C",
    "CNC",
    "CC(=O)[NH-]",
    "CC(=O)N",
    "CN=[N+]=[N-]",
    "[N-]=[N+]=[N-]",
    "O=S(=O)(C)[NH-]",
    "O=S(=O)(C)N",
    "C[N-]C",
    "C[N-]C",
    "C[N-]",
    "NCC(=O)O"
  };

  static String snapshot(StereoMolecule m, int level) {
    m.ensureHelperArrays(level);
    int charge = 0, hydrogen = 0, aromatic = 0;
    for (int i = 0; i < m.getAtoms(); i++) {
      charge += m.getAtomCharge(i);
      if (m.getAtomicNo(i) == 7) hydrogen += m.getAllHydrogens(i);
      if (m.isAromaticAtom(i)) aromatic++;
    }
    return charge + " " + hydrogen + " " + aromatic;
  }

  public static void main(String[] args) throws Exception {
    for (int k = 0; k < CASES.length; k++) {
      for (int level :
          new int[] {Molecule.cHelperRings, Molecule.cHelperCIP, Molecule.cHelperAll}) {
        for (int seed = 0; seed < 12; seed++) {
          var m = new SmilesParser().parseMolecule(CASES[k]);
          if (k == 12) {
            int zinc = m.addAtom(30);
            m.setAtomCharge(zinc, 2);
            m.addBond(1, zinc, Molecule.cBondTypeMetalLigand);
          }
          if (k == 13) m.setAtomAbnormalValence(1, 2);
          if (k == 14) m.setAtomRadical(1, Molecule.cAtomRadicalStateD);
          m.ensureHelperArrays(level);
          int n = m.getAtoms();
          for (int i = 0; i < n; i++) m.setAtomMapNo(i, i + 1, false);
          if (seed == 1) m.swapAtoms(0, Math.min(2, n - 1));
          if (seed > 1) {
            var r = new Random(seed);
            for (int i = n - 1; i > 0; i--) m.swapAtoms(i, r.nextInt(i + 1));
          }
          m.ensureHelperArrays(level);
          var labels = new HashMap<Integer, List<Integer>>();
          for (int i = 0; i < n; i++)
            labels.put(
                m.getAtomMapNo(i),
                List.of(
                    m.getAtomicNo(i),
                    m.getAtomMass(i),
                    m.getAtomRadical(i),
                    m.getAtomAbnormalValence(i)));
          DockingUtils.assignLikelyProtonationStates(m);
          String first = snapshot(m, level);
          DockingUtils.assignLikelyProtonationStates(m);
          String next = snapshot(m, level);
          for (int i = 0; i < m.getAtoms(); i++) {
            if (!List.of(
                    m.getAtomicNo(i),
                    m.getAtomMass(i),
                    m.getAtomRadical(i),
                    m.getAtomAbnormalValence(i))
                .equals(labels.remove(m.getAtomMapNo(i)))) throw new AssertionError("label");
          }
          if (!labels.isEmpty()) throw new AssertionError("missing");
          System.out.println(k + " " + level + " " + seed + " " + first + " " + next);
        }
      }
    }
  }
}
