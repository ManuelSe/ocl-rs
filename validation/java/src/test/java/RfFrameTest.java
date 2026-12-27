import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.interaction.rf.InteractionGeometry;

class RfFrameTest {
  private record Frame(String smiles, int center, int type, String label, double[][] points) {}

  private static final double[] O = {0, 0, 0}, R = {-1, 0, 0}, F = {-1, 1, 0};
  private static final double EPS = 5e-11;
  private static final List<Frame> CASES =
      List.of(
          new Frame(
              "FS(F)(F)(F)(F)F",
              1,
              0,
              "n>4",
              new double[][] {R, O, {1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}),
          new Frame("O", 0, 1, "n0", new double[][] {O}),
          new Frame("CC", 1, 2, "n1-sp/n1", new double[][] {R, O}),
          new Frame("CC=O", 2, 3, "n1-sp2", new double[][] {F, R, O}),
          new Frame("CCO", 2, 4, "n1-sp3n2", new double[][] {F, R, O}),
          new Frame("CC(C)O", 3, 5, "n1-sp3n3", new double[][] {{-1, 1, 1}, R, {-1, 1, -1}, O}),
          new Frame(
              "CC(C)(C)O", 4, 6, "n1-sp3n4", new double[][] {F, R, {-1, -.5, 1}, {-1, -.5, -1}, O}),
          new Frame("CC#N", 1, 7, "n2sp", new double[][] {R, O, {1, 0, 0}}),
          new Frame("CC=C", 1, 8, "n2sp2", new double[][] {F, O, {-1, -1, 0}}),
          new Frame("CCO", 1, 9, "n2sp3", new double[][] {F, O, {-1, -1, 0}}),
          new Frame(
              "CC(=O)N", 1, 10, "n3sp2", new double[][] {{0, 1, 0}, O, {0, -.5, 1}, {0, -.5, -1}}),
          new Frame("CC(O)F", 1, 11, "n3sp3", new double[][] {F, O, {-1, -.5, 1}, {-1, -.5, -1}}),
          new Frame(
              "CC(O)(F)Cl",
              1,
              12,
              "n4",
              new double[][] {R, O, {.5, 1, 0}, {.5, -.5, 1}, {.5, -.5, -1}}));

  private static Coordinates position(double[] xyz, int transform) {
    double x = xyz[0], y = xyz[1], z = xyz[2];
    return switch (transform) {
      case 0 -> new Coordinates(x, y, z);
      case 1 -> new Coordinates(5 - y, 3 + x, -4 + z);
      case 2 -> new Coordinates(1 - z, 3 + x, -4 + y);
      default -> new Coordinates(.6 * x - .8 * y - 2, .8 * x + .6 * y + 1, z + 3);
    };
  }

  private static StereoMolecule build(Frame f, int transform) {
    var m = new SmilesParser().parseMolecule(f.smiles);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(f.points.length, m.getAtoms());
    for (int i = 0; i < m.getAtoms(); i++)
      m.getAtomCoordinates(i).set(position(f.points[i], transform));
    return m;
  }

  private static void verify(Frame f, InteractionGeometry g, int x, int y) {
    assertEquals(f.type, g.getType(), f.smiles);
    assertEquals(f.label, g.getTypeName(), f.smiles);
    double expected = f.type < 2 ? 0 : Math.acos((f.type == 10 ? Math.abs(x) : x) / Math.sqrt(3));
    assertEquals(expected, g.getAngle(), EPS, f.smiles);
    if (f.type == 2 || f.type == 7) {
      // The third reference site in these classes is a fixed laboratory-frame offset.
      assertTrue(g.getTorsion() >= 0 && g.getTorsion() <= Math.PI);
    } else {
      double torsion = f.type < 2 ? 0 : y == 1 ? Math.PI / 4 : 3 * Math.PI / 4;
      assertEquals(torsion, g.getTorsion(), EPS, f.smiles);
    }
  }

  @Test
  void analyticFrames() {
    for (Frame f : CASES)
      for (int transform = 0; transform < 4; transform++) {
        var m = build(f, transform);
        var other = new SmilesParser().parseMolecule("O");
        var mutable = new InteractionGeometry(m, f.center, null);
        for (int x : new int[] {-1, 1})
          for (int y : new int[] {-1, 1})
            for (int z : new int[] {-1, 1}) {
              var p = position(new double[] {x, y, z}, transform);
              other.getAtomCoordinates(0).set(p);
              verify(f, new InteractionGeometry(m, other, f.center, 0), x, y);
              verify(f, new InteractionGeometry(m, f.center, p), x, y);
              mutable.updateAngleAndTorsion(p);
              verify(f, mutable, x, y);
              mutable.updateAngleAndTorsion(null);
              assertEquals(0, mutable.getAngle());
              assertEquals(0, mutable.getTorsion());
              assertEquals(f.type, mutable.getType());
            }
      }
  }

  @Test
  void arbitraryPlane() {
    for (int index : new int[] {2, 7}) {
      Frame f = CASES.get(index);
      double[] remote = {1, 1, 1};
      var g = new InteractionGeometry(build(f, 0), f.center, position(remote, 0));
      var rotated = new InteractionGeometry(build(f, 1), f.center, position(remote, 1));
      assertEquals(g.getAngle(), rotated.getAngle(), EPS);
      assertEquals(0, g.getTorsion(), EPS);
      assertEquals(Math.PI / 2, rotated.getTorsion(), EPS);
    }
  }
}
