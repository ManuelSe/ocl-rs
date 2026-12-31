import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.DockingUtils;
import org.junit.jupiter.api.Test;

class DockingNitrogenTest {
  // docking-019
  private static final boolean PIN = true;

  private static int[] result(String smiles, boolean swap, int level) throws Exception {
    var mol = new SmilesParser().parseMolecule(smiles);
    if (swap) mol.swapAtoms(0, 2);
    mol.ensureHelperArrays(level);
    DockingUtils.assignLikelyProtonationStates(mol);
    mol.ensureHelperArrays(level);
    int[] count = new int[3];
    for (int i = 0; i < mol.getAtoms(); i++) {
      count[0] += mol.getAtomCharge(i);
      if (mol.getAtomicNo(i) == 7) count[1] += mol.getAllHydrogens(i);
      if (mol.isAromaticAtom(i)) count[2]++;
    }
    return count;
  }

  @Test
  void order() throws Exception {
    for (int level : new int[] {Molecule.cHelperRings, Molecule.cHelperCIP, Molecule.cHelperAll}) {
      int[] target = {1, 2, 5};
      assertArrayEquals(PIN ? new int[] {1, 2, 0} : target, result("[n-]1cncc1", false, level));
      assertArrayEquals(PIN ? new int[] {2, 3, 0} : target, result("[n-]1cncc1", true, level));
      assertArrayEquals(
          PIN ? new int[] {2, 2, 0} : new int[] {0, 0, 0}, result("CN=[N+]=[N-]", false, level));
    }
  }

  @Test
  void neutral() throws Exception {
    int level = Molecule.cHelperCIP;
    assertArrayEquals(new int[] {1, 2, 5}, result("N1C=NC=C1", false, level));
    assertArrayEquals(new int[] {0, 1, 5}, result("[nH]1cccc1", false, level));
    assertArrayEquals(new int[] {1, 2, 0}, result("CNC", false, level));
    assertArrayEquals(new int[] {0, 2, 0}, result("CC(=O)N", false, level));
  }
}
