import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;

class LocalGridTest {
  private static final boolean PIN = true;

  private static StereoMolecule points(double... xyz) {
    var m = new StereoMolecule();
    for (int i = 0; i < xyz.length; i += 3)
      m.getAtomCoordinates(m.addAtom(6)).set(xyz[i], xyz[i + 1], xyz[i + 2]);
    return m;
  }

  private static Set<Integer> within(StereoMolecule m, Coordinates q, double r) {
    var indices = new TreeSet<Integer>();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      double x = m.getAtomX(i) - q.x, y = m.getAtomY(i) - q.y, z = m.getAtomZ(i) - q.z;
      if (x * x + y * y + z * z <= r * r) indices.add(i);
    }
    return indices;
  }

  @Test
  void directDistance() {
    var m = points(0, 0, 0, 0, 0, 1, -1, 0, 0, 1, -1, 0, 0, 2, 0, 0, 0, 0);
    for (double width : new double[] {0.25, 1, 2}) {
      var g = new MoleculeGrid(m, width, new Coordinates(0.5, 1, 0.25));
      for (double r : new double[] {0, 0.75, 1, 1.5, 2, 3.25}) {
        for (int i = 0; i < m.getAllAtoms(); i++) {
          var q = m.getAtomCoordinates(i);
          var expected = within(m, q, r);
          assertEquals(expected, g.getNeighbours(q, r, true));
          assertTrue(g.getNeighbours(q, r).containsAll(expected));
          assertEquals(g.getNeighbours(q, r), g.getNeighbours(q, r, false, -1));
          expected.remove(i);
          assertEquals(expected, g.getNeighbours(m, i, r, true));
          var loose = g.getNeighbours(m, i, r);
          assertFalse(loose.contains(i));
          assertTrue(loose.containsAll(expected));
        }
        for (var q : List.of(new Coordinates(-3, 0, 0), new Coordinates(2, 1, 1))) {
          var expected = within(m, q, r);
          assertEquals(!expected.isEmpty(), g.hasNeighbours(q, r));
          assertEquals(expected, g.getNeighbours(q, r, true));
        }
      }
    }
  }

  @Test
  void bins() {
    var m = points(-3, 2, 1, 2, 3, 1, 0, 2.5, 4);
    var g = new MoleculeGrid(m, 0.5, new Coordinates(1, 2, 3));
    assertArrayEquals(new int[] {15, 11, 19}, g.getGridSize());
    for (int x = 0; x < 15; x++)
      for (int y = 0; y < 11; y++)
        for (int z = 0; z < 19; z++) {
          int[] index = {x, y, z};
          var c = g.getCartCoordinates(index);
          assertEquals(-4 + 0.5 * x, c.x);
          assertEquals(0.5 * y, c.y);
          assertEquals(-2 + 0.5 * z, c.z);
          assertArrayEquals(index, g.getGridCoordinates(c));
        }
    var a = new Coordinates(-3, 2, 1);
    var b = new Coordinates(0, 3, 4);
    var found = g.getNeighbours(new Coordinates[] {a, b}, 0);
    assertTrue(found.containsAll(Set.of(0, 2)));
    assertEquals(found, g.getNeighbours(new Coordinates[] {b, a}, 0));
  }

  @Test
  void closeControl() {
    var m = points(-0.5, 0, 0, 0, 0.5, 0, 3, 0, 0);
    var g = new MoleculeGrid(m);
    assertEquals(0, g.getClosestNeighbour(new Coordinates(), 1));
    assertEquals(1, g.getClosestNeighbour(new Coordinates(0, 0.4, 0), 1));
    assertEquals(-1, g.getClosestNeighbour(new Coordinates(0, 4, 0), 1));
    assertEquals(-1, new MoleculeGrid(points()).getClosestNeighbour(new Coordinates(), 1));
  }

  @Test
  void cutoff() {
    var q = new Coordinates();
    for (double scale : new double[] {0.25, 0.5, 1, 2, 4, 8}) {
      var g = new MoleculeGrid(points(0.75 * scale, 0, 0, scale, 0, 0));
      assertTrue(g.hasNeighbours(q, scale));
      assertEquals(PIN && scale >= 2 ? -1 : 0, g.getClosestNeighbour(q, scale));
      var far = new MoleculeGrid(points(0, 1.25 * scale, 0));
      assertFalse(far.hasNeighbours(q, scale));
      assertEquals(PIN && scale <= 0.5 ? 0 : -1, far.getClosestNeighbour(q, scale));
    }
  }

  @Test
  void sameCell() {
    var m = points(0, 0, 0, 4, 2, 7);
    var g = new MoleculeGrid(m, 1, new Coordinates(1, 1, 1));
    m.setAtomX(0, 0.5);
    g.updateGrid(m);
    assertFalse(g.hasNeighbours(new Coordinates(), 0.25));
    assertEquals(Set.of(0), g.getNeighbours(new Coordinates(0.5, 0, 0), 0, true));
  }

  @Test
  void relocation() {
    var m = points(0, 0, 1, 4, 2, 7, 1, 2, 5);
    var g = new MoleculeGrid(m, 1, new Coordinates(1, 1, 1));
    var old = new Coordinates(m.getAtomCoordinates(2));
    var next = new Coordinates(3, 1, 1);
    m.getAtomCoordinates(2).set(next);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> g.updateGrid(m));
    } else {
      for (int i = 0; i < 4; i++) {
        var from = i % 2 == 0 ? old : next;
        var to = i % 2 == 0 ? next : old;
        m.getAtomCoordinates(2).set(to);
        g.updateGrid(m);
        assertFalse(g.getNeighbours(from, 0).contains(2));
        assertEquals(Set.of(2), g.getNeighbours(to, 0, true));
        assertEquals(Set.of(0), g.getNeighbours(m.getAtomCoordinates(0), 0, true));
        assertEquals(Set.of(1), g.getNeighbours(m.getAtomCoordinates(1), 0, true));
      }
    }
  }
}
