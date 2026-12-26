import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.DockingUtils;
import org.junit.jupiter.api.Test;

class DockingFrameAuditTest {
  @Test void centroidAndMoment() throws Exception {
    var m = new SmilesParser().parseMolecule("CO");
    m.addBond(0, m.addAtom(1));
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(2, m.getAtoms());
    m.getAtomCoordinates(0).set(1,2,3);
    m.getAtomCoordinates(1).set(-1,4,1);
    m.getAtomCoordinates(2).set(6,1,-1);
    var conf = new Conformer(m);
    for (var c : new Coordinates[]{DockingUtils.getCOM(m), DockingUtils.getCOM(conf)}) {
      assertEquals(0, c.x);
      assertEquals(3, c.y);
      assertEquals(2, c.z);
    }
    // Raw second moments of all three positions, without recentering.
    int[][] sums = {{38,4,-4},{4,21,9},{-4,9,11}};
    var matrix = DockingUtils.calculateMassCovarianceMatrix(conf);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) assertEquals(sums[i][j]/3., matrix.get(i,j));
    conf.getCoordinates(0).x += 2;
    assertEquals(1, DockingUtils.getCOM(conf).x);
    assertEquals(0, DockingUtils.getCOM(m).x);
  }

  @Test void principalAxes() throws Exception {
    var m = new SmilesParser().parseMolecule("CCCCCC");
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    // Three antipodal pairs in an orthogonal basis from a 3-4-5 triangle.
    for (int angle = 0; angle < 360; angle += 15) {
      double u = Math.cos(Math.toRadians(angle)), v = Math.sin(Math.toRadians(angle));
      double[][] axes = {{3*u,3*v,4}, {-v,u,0}, {1.6*u,1.6*v,-1.2}};
      var c = new Conformer(m);
      for (int i = 0; i < 6; i++) {
        double[] a = axes[i/2];
        int sign = i % 2 == 0 ? 1 : -1;
        c.getCoordinates(i).set(sign*a[0],sign*a[1],sign*a[2]);
      }
      double[][] r = DockingUtils.createInitialOrientation(c).getArray();
      double det = 0;
      for (int i = 0; i < 3; i++) {
        int j = (i+1)%3, k = (i+2)%3;
        det += r[0][i]*(r[1][j]*r[2][k]-r[1][k]*r[2][j]);
        for (int a = 0; a < 3; a++) {
          double dot = 0;
          for (int l = 0; l < 3; l++) dot += r[l][i] * r[l][a];
          assertEquals(i == a ? 1 : 0, dot, 1e-13);
        }
      }
      assertEquals(1, det, 1e-13);
      // No sign convention is imposed on singular vectors.
      for (int i = 0; i < 6; i++) {
        var p = c.getCoordinates(i);
        double[] a = axes[i/2];
        double[] actual = {p.x,p.y,p.z};
        for (int j = 0; j < 3; j++) {
          double want = (a[0]*r[0][j] + a[1]*r[1][j] + a[2]*r[2][j]) * (i%2 == 0 ? 1 : -1);
          assertEquals(want, actual[j], 1e-13);
          double size = i/2 == 0 ? 5 : i/2 == 1 ? 1 : 2;
          int axis = i/2 == 0 ? 0 : i/2 == 1 ? 2 : 1;
          assertEquals(j == axis ? size : 0, Math.abs(actual[j]), 1e-13);
        }
      }
    }
  }
}
