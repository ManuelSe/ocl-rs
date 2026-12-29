import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphWalkerTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  @Test
  void cycleAndDirection() {
    var m = parse("CC1CCC1");
    Set<List<Integer>> paths = new HashSet<>();
    var walker =
        new GraphWalker(m, 12) {
          @Override
          public boolean qualifiesAsFirst(int parent, int atom, int bond) {
            assertEquals(bond, m.getBond(parent, atom));
            return super.qualifiesAsFirst(parent, atom, bond);
          }

          @Override
          public boolean qualifiesAsNext(int parent, int atom, int bond, int size) {
            assertTrue(size >= 2 && size <= 5);
            return super.qualifiesAsNext(parent, atom, bond, size);
          }

          @Override
          public boolean qualifiesAsFinal(int parent, int atom, int bond, int size) {
            return super.qualifiesAsFinal(parent, atom, bond, size) && size >= 3;
          }

          @Override
          public double calculatePathScore(int last, int[] parent) {
            List<Integer> path = new ArrayList<>();
            for (int i = last; i != -1; i = parent[i]) {
              assertFalse(path.contains(i));
              path.add(0, i);
            }
            assertTrue(paths.add(path));
            return 10 * path.size() + last;
          }
        };
    walker.find(0, -1);
    assertEquals(
        Set.of(
            List.of(0, 1, 2),
            List.of(0, 1, 2, 3),
            List.of(0, 1, 2, 3, 4),
            List.of(0, 1, 4),
            List.of(0, 1, 4, 3),
            List.of(0, 1, 4, 3, 2)),
        paths);
    assertEquals(54, walker.getBestScore());
    assertArrayEquals(new int[] {0, 1, 2, 3, 4}, walker.getBestScoringPath());
    paths.clear();
    walker.find(1, 4);
    assertEquals(Set.of(List.of(1, 4, 3), List.of(1, 4, 3, 2)), paths);
    assertEquals(42, walker.getBestScore());
    assertArrayEquals(new int[] {1, 4, 3, 2}, walker.getBestScoringPath());
    var simple = new GraphWalker(parse("CO"), 12);
    // Preflight a single available route as in BondOrderCalculator.tryChangeTautomer.
    assertTrue(simple.qualifiesAsFirst(0, 1, 0));
    assertTrue(simple.qualifiesAsNext(0, 1, 0, 2));
    assertTrue(simple.qualifiesAsFinal(0, 1, 0, 2));
    assertEquals(0, simple.calculatePathScore(1, new int[] {-1, 0}));
    simple.find(0, -1);
    assertEquals(0, simple.getBestScore());
    assertArrayEquals(new int[] {0, 1}, simple.getBestScoringPath());
  }

  private static int atom(Molecule3D m, int z, double x, double y, double h) {
    int i = m.addAtom(z);
    m.setAtomX(i, x);
    m.setAtomY(i, y);
    m.setAtomZ(i, h);
    return i;
  }

  // Two disconnected planar carbon centres. In the second, the last bond points out of plane.
  private static int centre(Molecule3D m, double length, boolean blocked) {
    double x = blocked ? 8 : 0;
    int root = atom(m, 6, x, 0, 1);
    int right = atom(m, 6, x + length, 0, 1);
    int bond = m.addBond(root, right, Molecule.cBondTypeSingle);
    double radius = blocked ? 1.34 : 1.52;
    for (int sign : new int[] {-1, 1}) {
      int neighbour = atom(m, blocked ? 9 : 6, x - radius / 2, sign * radius * Math.sqrt(3) / 2, 1);
      m.addBond(root, neighbour, Molecule.cBondTypeSingle);
    }
    if (blocked) m.addBond(right, atom(m, 6, x + length + 0.75, 0, 2.3), Molecule.cBondTypeSingle);
    return bond;
  }

  private static int order(double length, int placement) throws Exception {
    var m = new Molecule3D();
    if (placement < 0) centre(m, 1.37, true);
    int target = centre(m, length, false);
    if (placement > 0) centre(m, 1.37, true);
    var calculator = new BondOrderCalculator(m);
    calculator.calculateBondOrders();
    return m.getBondOrder(target);
  }

  @Test
  void geometryControls() throws Exception {
    for (int placement : new int[] {-1, 0, 1}) {
      assertEquals(2, order(1.34, placement));
      assertEquals(1, order(1.52, placement));
    }
  }

  private static void checkWalker() {
    var m = parse("NCCO");
    var w =
        new GraphWalker(m, 12) {
          @Override
          public boolean qualifiesAsFinal(int p, int a, int b, int size) {
            return m.getAtomicNo(a) == 8;
          }

          @Override
          public double calculatePathScore(int a, int[] parent) {
            return 1.0;
          }
        };
    assertNull(w.getBestScoringPath());
    double initial = w.getBestScore();
    w.find(0, -1);
    int[] path = w.getBestScoringPath();
    assertArrayEquals(new int[] {0, 1, 2, 3}, path);
    assertEquals(1, w.getBestScore());
    w.find(1, 0);
    assertTrue(Double.isNaN(w.getBestScore()));
    assertArrayEquals(PIN ? path : null, w.getBestScoringPath());
    w.find(1, 2);
    assertArrayEquals(new int[] {1, 2, 3}, w.getBestScoringPath());
    assertEquals(1, w.getBestScore());
    w.find(3, -1);
    assertTrue(Double.isNaN(w.getBestScore()));
    assertArrayEquals(PIN ? new int[] {1, 2, 3} : null, w.getBestScoringPath());
    assertArrayEquals(new int[] {0, 1, 2, 3}, path);
    assertEquals(PIN ? 0 : Double.NaN, initial);
  }

  @Test
  void previousPath() {
    assertAll(
        GraphWalkerTest::checkWalker,
        () -> {
          for (int hundredths = 143; hundredths <= 147; hundredths++) {
            double length = hundredths / 100.0;
            assertEquals(2, order(length, 0));
            assertEquals(2, order(length, -1));
            assertEquals(PIN ? 1 : 2, order(length, 1));
          }
        });
  }
}
