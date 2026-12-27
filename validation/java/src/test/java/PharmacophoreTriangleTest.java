import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.alignment3d.transformation.TransformationSequence;
import com.actelion.research.chem.phesa.pharmacophore.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import java.util.*;
import org.junit.jupiter.api.Test;

class PharmacophoreTriangleTest {
  private static final boolean PIN = true;
  private static final int[][] ORDERS = {
    {0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}
  };
  private static final Functionality N = Functionality.NEG_CHARGE,
      P = Functionality.POS_CHARGE,
      A = Functionality.AROM_RING;
  private static final Coordinates[] BASE = {p(2, 0, 0), p(0, 3, 0), p(-2, -3, 0)};
  private static final double[] LENGTHS = {Math.sqrt(13), 5, Math.sqrt(40)};

  private static Coordinates p(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static double[] xyz(Coordinates a) {
    return new double[] {a.x, a.y, a.z};
  }

  private static void same(Coordinates want, Coordinates got) {
    assertArrayEquals(xyz(want), xyz(got), 1e-12);
  }

  private static PPGaussian feature(int i, Coordinates c, Functionality f) {
    return new PPGaussian(6, new SimplePharmacophorePoint(i, c, f));
  }

  private static Map<Integer, ArrayList<PPTriangle>> triangles(
      Coordinates[] points, Functionality... types) {
    List<PPGaussian> list = new ArrayList<>();
    for (int i = 0; i < points.length; i++)
      list.add(feature(i, points[i], types.length == 0 ? N : types[i]));
    return PPTriangleCreator.create(list, p(0, 0, 1));
  }

  private static PPTriangle triangle(Coordinates[] points) {
    return triangles(points).get(222).get(0);
  }

  private static double similarity(PPTriangle a, PPTriangle b) {
    return a.getMatchingTransform(b, new TransformationSequence(), false);
  }

  @Test
  void canonicalEdges() {
    assertArrayEquals(new int[] {2, 3, 6}, new int[] {N.getIndex(), P.getIndex(), A.getIndex()});
    for (int[] order : ORDERS) {
      var points = new Coordinates[3];
      var types = new Functionality[3];
      for (int i = 0; i < 3; i++) {
        points[i] = BASE[order[i]];
        types[i] = new Functionality[] {N, P, A}[order[i]];
      }
      var t = triangle(points);
      assertEquals(222, t.getHash());
      assertArrayEquals(LENGTHS, t.getEdgeLengths(), 1e-12);
      assertEquals(1, similarity(triangle(BASE), t), 1e-12);
      var mixed = triangles(points, types);
      assertEquals(Set.of(632), mixed.keySet());
      assertArrayEquals(LENGTHS, mixed.get(632).get(0).getEdgeLengths(), 1e-12);
      assertTrue(PPTriangleMatcher.getMatchingTransforms(mixed, triangles(BASE), 0, 0).isEmpty());
    }
    for (var types : List.of(new Functionality[] {N, N, P}, new Functionality[] {N, P, P})) {
      int key = types[1] == N ? 322 : 332;
      var swapped = BASE.clone();
      Collections.swap(Arrays.asList(swapped), types[1] == N ? 0 : 1, types[1] == N ? 1 : 2);
      assertArrayEquals(LENGTHS, triangles(swapped, types).get(key).get(0).getEdgeLengths(), 1e-12);
    }
  }

  @Test
  void limitsAndLabels() {
    var points = new Coordinates[] {p(0, 0, 0), p(2.5, 0, 0), p(0, 4, 0)};
    assertEquals(1, triangles(points).get(222).size());
    points[1].x = Math.nextDown(2.5);
    assertTrue(triangles(points).isEmpty());
    points[1].x = 2.5;
    assertEquals(
        1,
        triangles(new Coordinates[] {points[0], points[1], points[2], p(.009, 0, 0)})
            .get(222)
            .size());
    assertTrue(triangles(new Coordinates[] {points[0], points[1]}).isEmpty());
    // Same frame, different y extents. The two outer points move by 1 Å.
    var ref = isosceles(3);
    var at = isosceles(4);
    assertEquals(2.0 / 3, similarity(ref.get(632).get(0), at.get(632).get(0)), 1e-12);
    assertTrue(PPTriangleMatcher.getMatchingTransforms(ref, at, 0, 0, false).isEmpty());
    assertEquals(
        1, PPTriangleMatcher.getMatchingTransforms(ref, isosceles(3.999), 0, 0, false).size());
    for (double scale : new double[] {1.0, 1.27, 1.28}) {
      var b = Arrays.stream(BASE).map(c -> c.scaleC(scale)).toArray(Coordinates[]::new);
      var target = triangles(BASE);
      var fit = triangles(b);
      double score = 1 - (scale - 1) * (5 + Math.sqrt(13)) / 6;
      var direct = PPTriangleMatcher.getMatchingTransforms(target, fit, 7, 11, false);
      var weighted = PPTriangleMatcher.getMatchingTransforms(target, fit, 7, 11);
      assertEquals(score > .6 ? 1 : 0, direct.size());
      assertEquals(1, weighted.size());
      var result = weighted.get(0);
      // 0.33333 is the upstream directional weight for each aligned vector.
      assertEquals(score * .99999, result.getSimilarity(), 1e-12);
      assertEquals(7, result.getRefConformerIndex());
      assertEquals(11, result.getConformerIndex());
      if (!direct.isEmpty()) assertEquals(score, direct.get(0).getSimilarity(), 1e-12);
    }
  }

  private static Map<Integer, ArrayList<PPTriangle>> isosceles(double a) {
    return triangles(new Coordinates[] {p(4, 0, 0), p(-2, a, 0), p(-2, -a, 0)}, N, P, A);
  }

  private static List<int[]> frames() {
    var list = new ArrayList<int[]>();
    for (int i = 0; i < ORDERS.length; i++)
      for (int a : new int[] {-1, 1})
        for (int b : new int[] {-1, 1}) {
          int[] o = ORDERS[i];
          list.add(
              new int[] {a * (1 + o[0]), b * (1 + o[1]), (i < 3 ? 1 : -1) * a * b * (1 + o[2])});
        }
    return list;
  }

  // Axis labels ±1, ±2, ±3 select signed Cartesian components. No OCL rotations.
  private static Coordinates orient(Coordinates c, int[] axis, boolean inverse) {
    double[] in = xyz(c), out = new double[3];
    for (int i = 0; i < 3; i++) {
      int j = Math.abs(axis[i]) - 1;
      out[inverse ? j : i] = Integer.signum(axis[i]) * in[inverse ? i : j];
    }
    return p(out[0], out[1], out[2]);
  }

  private static Map<Integer, ArrayList<PPTriangle>> donors(int[] frame) {
    var dir = orient(p(0, 0, 1), frame, false);
    List<PPGaussian> list = new ArrayList<>();
    for (var c : BASE) {
      var h = orient(c, frame, false);
      var m = new StereoMolecule();
      m.addAtom(8);
      m.addAtom(1);
      m.addBond(0, 1, 1);
      m.getAtomCoordinates(0).set(h.subC(dir));
      m.getAtomCoordinates(1).set(h);
      list.add(new PPGaussian(8, new DonorPoint(m, 0, 1, 0)));
    }
    return PPTriangleCreator.create(list, dir);
  }

  // pptriangle-001
  @Test
  void noncommutingRotations() {
    int wrong = 0, missing = 0;
    for (int[] ref : frames())
      for (int[] fit : frames()) {
        var a = donors(ref);
        var b = donors(fit);
        var ta = a.get(111).get(0);
        var tb = b.get(111).get(0);
        assertNull(ta.getInitialRot());
        assertNull(tb.getInitialTranslate());
        var result = PPTriangleMatcher.getMatchingTransforms(a, b, 2, 5, false).get(0);
        assertEquals(1, result.getSimilarity(), 1e-12);
        assertArrayEquals(new double[3], ta.getInitialTranslate(), 1e-12);
        boolean mismatch = false;
        for (int i = 0; i < 3; i++) {
          var original = orient(BASE[i], fit, false);
          var want = orient(BASE[i], ref, false);
          var old = orient(orient(original, ref, false), fit, true);
          var actual = new Coordinates(original);
          result.getTransform().apply(actual);
          same(PIN ? old : want, actual);
          if (actual.distance(want) > 1e-10) mismatch = true;
          double[] basis = new double[3];
          basis[i] = 1;
          assertArrayEquals(
              xyz(orient(p(basis[0], basis[1], basis[2]), ref, true)),
              ta.getInitialRot()[i],
              1e-12);
        }
        if (mismatch) wrong++;
        var weighted = PPTriangleMatcher.getMatchingTransforms(a, b, 2, 5);
        var normal = orient(p(0, 0, 1), fit, false);
        var expected = orient(p(0, 0, 1), ref, false);
        var oldNormal = orient(orient(normal, ref, false), fit, true);
        assertEquals(PIN && expected.distance(oldNormal) > 0 ? 0 : 1, weighted.size());
        if (weighted.isEmpty()) missing++;
        else assertEquals(.99999, weighted.get(0).getSimilarity(), 1e-12);
        assertEquals(1, similarity(ta, tb), 1e-12);
      }
    assertEquals(PIN ? 456 : 0, wrong);
    assertEquals(PIN ? 400 : 0, missing);

    // Rotate the reference about X and the fit about Z in 30 degree steps.
    for (int i = 0; i < 12; i++)
      for (int j = 0; j < 12; j++) {
        double ca = Math.cos(i * Math.PI / 6), sa = Math.sin(i * Math.PI / 6);
        double cb = Math.cos(j * Math.PI / 6), sb = Math.sin(j * Math.PI / 6);
        var refPoints = new Coordinates[3];
        var fitPoints = new Coordinates[3];
        for (int k = 0; k < 3; k++) {
          var c = BASE[k];
          refPoints[k] = p(c.x, c.y * ca, c.y * sa);
          fitPoints[k] = p(cb * c.x - sb * c.y, sb * c.x + cb * c.y, 0);
        }
        var seq = new TransformationSequence();
        assertEquals(
            1, triangle(refPoints).getMatchingTransform(triangle(fitPoints), seq, false), 1e-12);
        for (int k = 0; k < 3; k++) {
          var c = new Coordinates(fitPoints[k]);
          var old = p(cb * c.x + sb * ca * c.y, -sb * c.x + cb * ca * c.y, sa * c.y);
          seq.apply(c);
          same(PIN ? old : refPoints[k], c);
        }
      }
    // The offset of the molecule centre must be rotated by the same operation.
    var a = new ArrayList<PPGaussian>();
    var b = new ArrayList<PPGaussian>();
    for (var c : BASE) {
      a.add(feature(0, p(c.x, 0, c.y), N));
      b.add(feature(0, p(-c.y, c.x, 0), N));
    }
    var reference = PPTriangleCreator.create(a, p(0, -1, 0));
    var fit = PPTriangleCreator.create(b, p(0, 0, 1));
    var alignments = PPTriangleMatcher.getMatchingTransforms(reference, fit, 2, 3);
    assertEquals(.99999 * (PIN ? Math.exp(-.5) : 1), alignments.get(0).getSimilarity(), 1e-12);
  }

  // pptriangle-002
  @Test
  void translatedCentroid() {
    for (double dx : new double[] {30, -30, 100000}) {
      var moved = Arrays.stream(BASE).map(c -> p(c.x + dx, c.y, c.z)).toArray(Coordinates[]::new);
      var target = triangle(BASE);
      var fit = triangle(moved);
      var t = new TransformationSequence();
      double score = target.getMatchingTransform(fit, t, false);
      double residual = PIN ? dx * 1e-5 : 0;
      assertEquals(1 - Math.abs(residual) / 2, score, 2e-11);
      assertArrayEquals(new double[] {residual - dx, 0, 0}, fit.getInitialTranslate(), 2e-11);
      for (int i = 0; i < 3; i++) {
        var c = new Coordinates(moved[i]);
        t.apply(c);
        assertEquals(BASE[i].x + residual, c.x, 2e-11);
        assertEquals(BASE[i].y, c.y, 1e-12);
      }
      assertEquals(
          PIN && dx == 100000 ? 0 : 1,
          PPTriangleMatcher.getMatchingTransforms(triangles(BASE), triangles(moved), 2, 5, false)
              .size());
    }
    // Zero separation of the fit centroid and its molecular centre.
    List<PPGaussian> features = new ArrayList<>();
    for (var c : BASE) features.add(feature(0, p(c.x + 30, c.y, 0), N));
    var centered = PPTriangleCreator.create(features, p(30, 0, 0)).get(222).get(0);
    double offset = PIN ? .0003 : 0;
    double com = Math.exp(-.25 * Math.sqrt(offset) - .125 * (1 + offset * offset));
    double expected = .99999 * (1 - offset / 2) * com;
    assertEquals(
        expected,
        triangle(BASE).getMatchingTransform(centered, new TransformationSequence(), true),
        1e-12);
  }

  // pptriangle-003
  @Test
  void zeroArea() {
    var line = triangles(new Coordinates[] {p(1, 0, 0), p(4, 0, 0), p(8, 0, 0)}, N, P, A);
    var t = line.get(632).get(0);
    var matches = PPTriangleMatcher.getMatchingTransforms(line, line, 2, 3, false);
    assertEquals(PIN ? 1 : 0, matches.size());
    var transform = new TransformationSequence();
    assertEquals(PIN ? 1 : 0, t.getMatchingTransform(t, transform, false), 1e-12);
    assertEquals(PIN ? 3 : 0, transform.getTransformations().size());
    var a = p(1, 0, 0);
    var b = p(4, 0, 0);
    transform.apply(a);
    transform.apply(b);
    // The fallback x axis produces three identical columns up to sign.
    assertEquals(PIN ? 3 * Math.sqrt(3) : 3, a.distance(b), 1e-12);
    var near = triangles(new Coordinates[] {p(1, 0, 0), p(4, .00001, 0), p(8, 0, 0)}, N, P, A);
    var valid = near.get(632).get(0);
    assertEquals(1, similarity(valid, valid), 1e-12);
    if (!PIN) {
      assertEquals(0, similarity(t, valid));
      assertEquals(0, similarity(valid, t));
    }
  }

  // pptriangle-004
  @Test
  void enumerationLimit() {
    int[] count = {19, 20, 21, 46, 65}, observed = {969, 1020, 1044, 1936, 2016};
    for (int n = 0; n < count.length; n++) {
      var points = new Coordinates[count[n]];
      for (int i = 0; i < points.length; i++) points[i] = p(3 * i, i * i * .125, 0);
      var generated = triangles(points);
      var t = generated.get(222);
      if (points.length == 20) {
        // The exact copy below falls in the part of the final batch beyond the limit.
        var tail = triangles(new Coordinates[] {points[9], points[18], points[19]});
        var matches = PPTriangleMatcher.getMatchingTransforms(generated, tail, 2, 3, false);
        assertEquals(PIN ? 8 : 7, matches.size());
        assertEquals(PIN ? 1 : 0, matches.stream().filter(x -> x.getSimilarity() == 1).count());
      }
      int size = points.length;
      int combinations = size * (size - 1) * (size - 2) / 6;
      assertEquals(PIN ? observed[n] : Math.min(1000, combinations), t.size());
      int index = 0;
      outer:
      for (int i = 0; i < points.length; i++)
        for (int j = i + 1; j < points.length; j++)
          for (int k = j + 1; k < points.length; k++) {
            var edges = new double[] {length(i, j), length(i, k), length(j, k)};
            Arrays.sort(edges);
            assertArrayEquals(edges, t.get(index++).getEdgeLengths(), 1e-12);
            if (index == t.size()) break outer;
          }
    }
  }

  private static double length(int i, int j) {
    return Math.hypot(3 * (i - j), (i * i - j * j) * .125);
  }
}
