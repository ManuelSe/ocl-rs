import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;

class ZincShellTest {
  // 3HS4 A Zn 301, His 94 NE2, His 96 NE2, His 119 ND1 and AZM 701 N1.
  private static final double[][] SITE = {
    {-6.720, -1.684, 15.288},
    {-7.451, -.821, 13.649},
    {-5.944, -3.406, 14.670},
    {-8.181, -2.362, 16.497},
    {-5.424, -.555, 16.188}
  };

  static Coordinates frame(int i, double radius, boolean turn) {
    double[] p = SITE[i], z = SITE[0];
    double x = radius * (p[0] - z[0]), y = radius * (p[1] - z[1]), t = radius * (p[2] - z[2]);
    return turn ? new Coordinates(t + 6, x - 1, y + 3) : new Coordinates(x, y, t);
  }

  private static void probe(
      LigandPose pose, int index, double radius, boolean turn, double expected) {
    Coordinates p = frame(index, radius, turn);
    pose.setState(new double[] {p.x, p.y, p.z, 0, 0, 0});
    assertEquals(0, pose.getLigConf().getCoordinates(0).distance(p), 1e-12);
    assertEquals(expected, pose.getContributions().get("METAL"), 1e-12);
  }

  @Test
  void vacancy() {
    for (boolean turn : new boolean[] {false, true})
      for (int a = 1; a <= 3; a++)
        for (int b = 1; b <= 3; b++) {
          if (a == b) continue;
          var rec = new Molecule3D();
          rec.setAtomCharge(rec.addAtom(30), 2);
          rec.getAtomCoordinates(0).set(frame(0, 1, turn));
          // Isolate just the geometry. Oxygen acceptors stand in for the three nitrogens.
          for (int i : new int[] {a, b, 6 - a - b})
            rec.getAtomCoordinates(rec.addAtom(8)).set(frame(i, 1, turn));
          rec.ensureHelperArrays(Molecule.cHelperCIP);
          var score =
              new ChemPLP(
                  rec,
                  new HashSet<>(List.of(0)),
                  new MoleculeGrid(rec, .5, new Coordinates(8, 8, 8)));
          var ligand = new StereoMolecule();
          ligand.addAtom(8);
          for (int i = 0; i < 2; i++) ligand.addBond(0, ligand.addAtom(1), 1);
          ligand.getAtomCoordinates(1).set(1, 0, 0);
          ligand.getAtomCoordinates(2).set(0, 1, 0);
          ligand.ensureHelperArrays(Molecule.cHelperCIP);
          var pose = new LigandPose(new Conformer(ligand), score, 1000);
          probe(pose, 4, 1, turn, -6);
          for (int i = 1; i <= 3; i++) probe(pose, i, 1, turn, 0);
          probe(pose, 4, 2, turn, 0);
          probe(pose, 4, 1, turn, -6);
        }
  }
}
