import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.Set;
import org.junit.jupiter.api.Test;

class LigandOrderTest {
  private static final boolean PIN = true;

  private static void check(int oxygen, int helpers, boolean ido) {
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) m.addAtom(i == oxygen ? 8 : 1);
    int x = (oxygen + 1) % 3, y = (oxygen + 2) % 3;
    m.addBond(oxygen, x, 1);
    m.addBond(oxygen, y, 1);
    m.setAtomX(x, 1);
    m.setAtomY(y, 1);
    if (helpers != 0) m.ensureHelperArrays(helpers);
    var grid = new MoleculeGrid(m, 1, new Coordinates(8, 8, 8));
    var receptor = new Molecule3D();
    AbstractScoringEngine engine =
        ido
            ? new IdoScore(receptor, Set.of(), new int[0], grid)
            : new ChemPLP(receptor, Set.of(), grid);
    var input = new Conformer(m);
    var sibling = new Conformer(m);
    var pose = new LigandPose(input, engine, 0);
    var c = pose.getLigConf();
    boolean needsSort = helpers == 0 && oxygen != 0;
    boolean misplaced = PIN && needsSort;
    assertEquals(8, c.getMolecule().getAtomicNo(0));
    assertEquals(misplaced ? 1.0 : 0.0, Math.hypot(c.getX(0), c.getY(0)));
    assertEquals(misplaced ? 120.83546490493865 : 0, engine.getFGValue(new double[9]), 1e-10);
    assertEquals(PIN || !needsSort, c == input);
    assertEquals(misplaced ? 1 : 8, sibling.getMolecule().getAtomicNo(helpers == 0 ? oxygen : 0));
    assertEquals(0, sibling.getX(helpers == 0 ? oxygen : 0));
    assertEquals(0, sibling.getY(helpers == 0 ? oxygen : 0));
  }

  @Test
  void fresh() {
    for (int oxygen = 1; oxygen < 3; oxygen++)
      for (boolean ido : new boolean[] {false, true}) check(oxygen, 0, ido);
  }

  @Test
  void stable() {
    for (boolean ido : new boolean[] {false, true}) {
      check(0, 0, ido);
      for (int helpers :
          new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP})
        for (int oxygen = 0; oxygen < 3; oxygen++) check(oxygen, helpers, ido);
    }
  }
}
