import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.interactions.InteractionPoint;
import org.junit.jupiter.api.Test;

class InteractionPointPlaneTest {
  private static final double EPS = 2e-12;

  private static void xyz(Coordinates p, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {p.x, p.y, p.z}, EPS);
  }

  @Test
  void leastSquaresPlane() {
    // (1,2,2), (2,1,-2), (2,-2,1) form three orthogonal axes of length three.
    var m = new SmilesParser().parseMolecule("c1ccccc1");
    for (double offset : new double[] {0, 5})
      for (double buckle : new double[] {0, .04}) {
        for (int i = 0; i < 6; i++) {
          double u = 1.4 * Math.cos(i * Math.PI / 3) / 3, v = 1.4 * Math.sin(i * Math.PI / 3) / 3;
          double n = (i % 2 == 0 ? 1 : -1) * buckle / 3;
          m.getAtomCoordinates(i)
              .set(
                  offset + u + 2 * v + 2 * n,
                  2 * offset + 2 * u + v - 2 * n,
                  -offset + 2 * u - 2 * v + n);
        }
        for (int[] order : new int[][] {{0, 1, 2, 3, 4, 5}, {4, 3, 1, 2, 0, 5}}) {
          var point = new InteractionPoint(m, order, 57);
          assertEquals(order[0], point.getAtom());
          assertArrayEquals(order, point.getAtoms());
          assertSame(m, point.getMol());
          assertEquals(57, point.getType());
          xyz(point.getCenter(), offset, 2 * offset, -offset);
          var normal = point.calculatePlaneNormal();
          assertEquals(1, normal.dist(), EPS);
          assertEquals(1, Math.abs((2 * normal.x - 2 * normal.y + normal.z) / 3), EPS);
          double residual = 0;
          for (int i : order) {
            var d = m.getAtomCoordinates(i).subC(point.getCenter());
            residual += Math.pow(d.dot(normal), 2);
          }
          assertEquals(6 * buckle * buckle, residual, EPS);
        }
      }
  }

  @Test
  void centerOwnership() {
    var m = new SmilesParser().parseMolecule("CCO");
    m.getAtomCoordinates(0).set(1, 2, 3);
    m.getAtomCoordinates(1).set(2, 4, 6);
    m.getAtomCoordinates(2).set(3, 6, 9);
    var one = new InteractionPoint(m, 2, 12);
    assertEquals(2, one.getAtom());
    assertArrayEquals(new int[] {2}, one.getAtoms());
    assertSame(m.getAtomCoordinates(2), one.getCenter());
    int[] atoms = {0, 1, 2};
    var group = new InteractionPoint(m, atoms, 13);
    assertSame(atoms, group.getAtoms());
    var first = group.getCenter();
    xyz(first, 2, 4, 6);
    one.getCenter().z += 3;
    xyz(group.getCenter(), 2, 4, 7);
    xyz(first, 2, 4, 6);
    first.x = -1;
    xyz(group.getCenter(), 2, 4, 7);
    xyz(m.getAtomCoordinates(2), 3, 6, 12);
  }
}
