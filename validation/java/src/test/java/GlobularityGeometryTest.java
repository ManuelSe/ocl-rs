import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.prediction.GlobularityCalculator;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

@Isolated
class GlobularityGeometryTest {
  private static final double EPS = 1e-11;

  private static StereoMolecule molecule(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  // An orthogonal matrix with determinant one, followed by translation.
  private static Coordinates move(double x, double y, double z) {
    return new Coordinates(
        (x + 8 * y + 4 * z) / 9 + 7,
        (8 * x + y - 4 * z) / 9 - 13,
        (-4 * x + 4 * y - 7 * z) / 9 + 5);
  }

  private static Conformer fixture(double height, double scale) {
    var c = new Conformer(molecule("FC(Cl)(Br)I"));
    c.setCoordinates(1, move(0, 0, 0));
    int i = 0;
    for (int x : new int[] {-1, 1})
      for (int y : new int[] {-1, 1}) {
        if (i == 1) i++;
        c.setCoordinates(i++, move(2 * x * scale, 1.5 * y * scale, height * x * y * scale));
      }
    return c;
  }

  private static double squareDistance(Conformer c, int i, int j) {
    double dx = c.getX(i) - c.getX(j), dy = c.getY(i) - c.getY(j), dz = c.getZ(i) - c.getZ(j);
    return dx * dx + dy * dy + dz * dz;
  }

  @Test
  void principalSpans() {
    for (double h : new double[] {0, .125, .75, 1.25})
      for (double s : new double[] {.25, 1, 4}) {
        var c = fixture(h, s);
        var initial = new Conformer(c);
        // Orthogonal columns with scatter eigenvalues 16, 9, 4h² before scaling.
        assertEquals(h / 2, jacobi(c), EPS);
        assertEquals(h / 2, GlobularityCalculator.assessGlobularityFromSVD(c), EPS);
        assertEquals(0, c.getX(1), EPS);
        assertEquals(0, c.getY(1), EPS);
        assertEquals(0, c.getZ(1), EPS);
        for (int i = 0; i < c.getSize(); i++)
          for (int j = 0; j < i; j++)
            assertEquals(squareDistance(initial, i, j), squareDistance(c, i, j), EPS);
        assertEquals(h / 2, GlobularityCalculator.assessGlobularityFromSVD(c), EPS);
      }
  }

  @Test
  void varianceOrder() {
    var c = new Conformer(molecule("CCCCCCCCCC"));
    int i = 0;
    // Eight box corners and two poles form a synthetic point cloud.
    for (int x : new int[] {-2, 2})
      for (double y : new double[] {-1.5, 1.5})
        for (double z : new double[] {-.5, .5}) c.setCoordinates(i++, move(x, y, z));
    c.setCoordinates(8, move(0, 0, 2.5));
    c.setCoordinates(9, move(0, 0, -2.5));
    // Scatter 32 > 18 > 14.5, yet the span of the third axis exceeds the first.
    assertEquals(1.25, jacobi(c), EPS);
    assertEquals(1.25, GlobularityCalculator.assessGlobularityFromSVD(c), EPS);
  }

  @Test
  void ensembleMean() {
    assertTrue(Double.isNaN(GlobularityCalculator.assessGlobularity((ConformerSet) null)));
    for (int reverse : new int[] {1, -1}) {
      var set = new ConformerSet();
      for (double h : new double[] {0, .25, .25, 1}) {
        var c = fixture(h, 1);
        c.setEnergy(100 * h);
        set.add(reverse == 1 ? set.size() : 0, c);
      }
      assertEquals(.1875, GlobularityCalculator.assessGlobularity(set), EPS);
      for (Conformer c : set) assertEquals(0, c.getX(1), EPS);
    }
  }

  @Test
  void generatedRank() {
    for (String s : new String[] {"N#N", "O=C=O", "O", "O=C=O.[Na+]"}) {
      var m = molecule(s);
      String id = m.getIDCode();
      int n = m.getAllAtoms();
      // Two or three points, including water's explicit H, cannot span 3D.
      for (int cap : new int[] {1, 4, 4})
        assertEquals(0, GlobularityCalculator.assessGlobularity(m, cap), EPS, s);
      assertEquals(id, m.getIDCode());
      assertEquals(n, m.getAllAtoms());
    }
  }

  @Test
  void stochasticEntry() {
    for (String s : new String[] {"C", "F[C@H](Cl)Br"}) {
      var m = molecule(s);
      String id = m.getIDCode();
      var saved = new Conformer(m);
      assertTrue(Double.isNaN(GlobularityCalculator.assessGlobularity(m, 0)));
      for (int cap : new int[] {1, 3, 3, 7}) {
        double ratio = GlobularityCalculator.assessGlobularity(m, cap);
        // Full-rank tetrahedra, five atoms after H expansion. The variance bound
        // remains valid regardless of which poses the zero-seed generator retains.
        assertTrue(ratio > 0 && ratio <= Math.sqrt(5.0 / 2) + EPS, s);
      }
      assertEquals(id, m.getIDCode());
      assertEquals(saved.getSize(), m.getAllAtoms());
      for (int i = 0; i < saved.getSize(); i++) {
        assertEquals(saved.getX(i), m.getAtomX(i));
        assertEquals(saved.getY(i), m.getAtomY(i));
        assertEquals(saved.getZ(i), m.getAtomZ(i));
      }
    }
  }

  @Test
  void seededPoses() {
    for (String s : new String[] {"CCCCC", "F[C@H](Cl)Br"}) {
      var m = molecule(s);
      for (long seed : new long[] {12345, 91}) {
        double previous = Double.NaN;
        for (int pass = 0; pass < 2; pass++) {
          var set =
              new ConformerSetGenerator(7, ConformerGenerator.STRATEGY_LIKELY_RANDOM, false, seed)
                  .generateConformerSet(m);
          assertTrue(!set.isEmpty() && set.size() <= 7);
          double total = 0;
          for (Conformer c : set) {
            assertEquals(s.equals("CCCCC") ? 17 : 5, c.getSize());
            total += jacobi(c);
          }
          double result = GlobularityCalculator.assessGlobularity(set);
          assertEquals(total / set.size(), result, EPS);
          if (pass == 1) assertEquals(previous, result, EPS);
          previous = result;
        }
      }
    }
  }

  // Independently orthogonalize the centered coordinate columns with cyclic
  // Jacobi rotations. The production code decomposes a 3 x 3 scatter matrix.
  private static double jacobi(Conformer c) {
    int n = c.getSize();
    double[][] a = new double[3][n];
    for (int i = 0; i < n; i++) {
      a[0][i] = c.getX(i);
      a[1][i] = c.getY(i);
      a[2][i] = c.getZ(i);
    }
    for (double[] axis : a) {
      double mean = 0;
      for (double v : axis) mean += v / n;
      for (int i = 0; i < n; i++) axis[i] -= mean;
    }
    for (int sweep = 0; sweep < 12; sweep++)
      for (int j = 0; j < 2; j++)
        for (int k = j + 1; k < 3; k++) {
          double diff = 0, product = 0;
          for (int i = 0; i < n; i++) {
            double u = a[j][i], v = a[k][i];
            diff += u * u - v * v;
            product += u * v;
          }
          double theta = .5 * Math.atan2(2 * product, diff);
          double cos = Math.cos(theta), sin = Math.sin(theta);
          for (int i = 0; i < n; i++) {
            double u = a[j][i], v = a[k][i];
            a[j][i] = cos * u + sin * v;
            a[k][i] = cos * v - sin * u;
          }
        }
    return extent(a[2]) / extent(a[0]);
  }

  private static double extent(double[] axis) {
    double lo = axis[0], hi = lo;
    for (double v : axis) {
      lo = Math.min(lo, v);
      hi = Math.max(hi, v);
    }
    return hi - lo;
  }
}
