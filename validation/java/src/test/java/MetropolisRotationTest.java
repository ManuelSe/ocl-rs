import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesaflex.MetropolisMonteCarloHelper;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MetropolisRotationTest {
  private static final double EPS = 2e-12;

  private static StereoMolecule chain(int size, boolean explicit) {
    var m = new StereoMolecule();
    for (int i = 0; i < size; i++) {
      m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, 1);
      m.getAtomCoordinates(i).set(1.3 * i, .8 * (i % 2), i % 3 == 0 ? .3 : -.15);
    }
    if (explicit) ConformerGenerator.addHydrogenAtoms(m);
    return m;
  }

  private static Coordinates[] snapshot(StereoMolecule m) {
    Coordinates[] points = new Coordinates[m.getAllAtoms()];
    for (int i = 0; i < points.length; i++) points[i] = new Coordinates(m.getAtomCoordinates(i));
    return points;
  }

  private static void unchanged(StereoMolecule m, Coordinates[] start) {
    assertEquals(start.length, m.getAllAtoms());
    for (int i = 0; i < start.length; i++)
      assertEquals(0, start[i].distance(m.getAtomCoordinates(i)), EPS);
  }

  // Project the terminal bonds into the plane normal to the central bond.
  private static double phase(Coordinates[] p, int bond) {
    Coordinates axis = p[bond + 1].subC(p[bond]).unitC();
    Coordinates x = axis.cross(p[bond - 1].subC(p[bond]));
    Coordinates y = axis.cross(p[bond + 2].subC(p[bond + 1]));
    return atan2(axis.dot(y.cross(x)), x.dot(y));
  }

  private static void verify(
      StereoMolecule m, Coordinates[] start, int n, int chosen, double angle) {
    Coordinates[] now = snapshot(m);
    for (int j = 1; j < n - 2; j++) {
      double delta = phase(now, j) - phase(start, j);
      assertEquals(0, IEEEremainder(delta - (j == chosen ? angle : 0), 2 * PI), EPS);
    }
    boolean left = chosen + 1 <= n - chosen - 1;
    // Keep either side in a tie. The measured sign of the dihedral is independent of that choice.
    if (chosen + 1 == n - chosen - 1) left = now[0].distance(start[0]) > EPS;
    double turn = left ? angle : -angle;
    Coordinates origin = start[chosen], unit = start[chosen + 1].subC(origin).unitC();
    for (int i = 0; i < now.length; i++) {
      int parent = i < n ? i : m.getConnAtom(i, 0);
      boolean moving = (parent <= chosen) == left;
      if (!moving) {
        assertEquals(0, now[i].distance(start[i]), EPS);
        continue;
      }
      Coordinates v = start[i].subC(origin);
      Coordinates parallel = unit.scaleC(unit.dot(v)), normal = v.subC(parallel);
      Coordinates target =
          origin
              .addC(parallel)
              .add(normal.scaleC(cos(turn)))
              .add(unit.cross(normal).scaleC(sin(turn)));
      assertEquals(0, now[i].distance(target), EPS);
    }
  }

  @Test
  void seededSteps() {
    for (int n : new int[] {4, 5, 6, 7, 8, 11, 14})
      for (boolean explicit : new boolean[] {false, true}) {
        StereoMolecule m = chain(n, explicit);
        var mc = new MetropolisMonteCarloHelper(m);
        Coordinates[] start = snapshot(m);
        for (int pass = 0; pass < 2; pass++) {
          assertTrue(mc.init());
          unchanged(m, start);
          Random draws = new Random(1234);
          Set<Integer> visited = new HashSet<>();
          for (int i = 0; i < 96; i++) {
            int sign = draws.nextInt(2) == 0 ? -1 : 1;
            int b = draws.nextInt(n - 3) + 1;
            visited.add(b);
            // All simple-chain terminal bonds have mask value zero. Relevances are floats.
            double weight = 2f * min(b + 1, n - b - 1) / n;
            double maxWeight = 2f * (n / 2) / n;
            double angle = sign * toRadians(60 - 55 * weight / maxWeight);
            mc.step();
            verify(m, start, n, b, angle);
            mc.undoStep();
            unchanged(m, start);
          }
          assertEquals(n - 3, visited.size());
        }
      }
  }

  @Test
  void noAvailableRotor() {
    for (String s : List.of("C", "CC", "CCC", "C=C", "C1CCCCC1", "c1ccccc1", "O")) {
      var p = new SmilesParser();
      p.setRandomSeed(3);
      StereoMolecule m = p.parseMolecule(s);
      Coordinates[] before = snapshot(m);
      assertFalse(new MetropolisMonteCarloHelper(m).init(), s);
      unchanged(m, before);
    }
  }

  @Test
  void acceptanceThreshold() {
    // A decline d is accepted when d < -T log(U). Test immediately on both sides.
    for (double shift : new double[] {0, -.2, .2})
      for (double margin : new double[] {-1e-11, 1e-11}) {
        var mc = new MetropolisMonteCarloHelper(chain(7, false));
        assertTrue(mc.init());
        Random draws = new Random(1234);
        for (int i = 0; i < 128; i++) {
          double old = .5 + shift;
          assertTrue(mc.accept(old, old + .05)); // improvement consumes no draw
          assertTrue(mc.accept(old, old));
          draws.nextDouble();
          double limit = -.0043 * log(draws.nextDouble());
          assertEquals(margin < 0, mc.accept(old, old - (limit + margin)));
          assertFalse(mc.accept(.99, .01));
          draws.nextDouble();
        }
      }
  }

  @Test
  void acceptedAndRejectedMoves() {
    StereoMolecule m = chain(8, false);
    var mc = new MetropolisMonteCarloHelper(m);
    assertTrue(mc.init());
    Random draws = new Random(1234);
    int kept = 0;
    for (int k = 0; k < 80; k++) {
      Coordinates[] before = snapshot(m);
      int sign = draws.nextInt(2) == 0 ? -1 : 1;
      int b = draws.nextInt(5) + 1;
      double angle = sign * toRadians(60 - 55 * min(b + 1, 7 - b) / 4.0);
      mc.step();
      verify(m, before, 8, b, angle);
      boolean accepted = mc.accept(.5, .495);
      assertEquals(.005 < -.0043 * log(draws.nextDouble()), accepted);
      if (accepted) kept++;
      else {
        mc.undoStep();
        unchanged(m, before);
      }
    }
    assertTrue(kept > 0 && kept < 80);
  }
}
