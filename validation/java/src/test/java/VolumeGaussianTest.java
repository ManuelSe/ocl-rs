import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.alignment3d.transformation.Rotation;
import com.actelion.research.chem.alignment3d.transformation.Scaling;
import com.actelion.research.chem.alignment3d.transformation.Translation;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.phesa.*;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;

class VolumeGaussianTest {
  private static final boolean PIN = true;
  private static final int[] ROLES = {VolumeGaussian.INCLUSION, VolumeGaussian.EXCLUSION};
  private static final double[][] TURN = {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}};
  private static final double ALPHA = 2.41798793102 / Math.pow(1.77f, 2);

  private static Coordinates xyz(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static void check(Coordinates p, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {p.x, p.y, p.z}, 1e-12);
  }

  private static StereoMolecule pair(int x) {
    var m = new SmilesParser().parseMolecule("CC");
    m.ensureHelperArrays(StereoMolecule.cHelperNeighbours);
    m.getAtomCoordinates(0).set(xyz(x, 0, 0));
    m.getAtomCoordinates(1).set(xyz(x, 2, 0));
    return m;
  }

  private static MolecularVolume volume(int x, int role) {
    var v = new MolecularVolume(pair(x));
    v.getVolumeGaussians().add(new VolumeGaussian(0, 6, xyz(x, 0, 0), xyz(2, 1, 0), role));
    v.updateCOM();
    return v;
  }

  private static VolumeGaussian sphere(MolecularVolume v) {
    return v.getVolumeGaussians().get(0);
  }

  private static double overlap(double distanceSquared) {
    if (distanceSquared >= 3.2 * 3.2) return 0;
    return 8 * Math.pow(Math.PI / (2 * ALPHA), 1.5) * Math.exp(-ALPHA * distanceSquared / 2);
  }

  private static void score(
      MolecularVolume v, int role, double x, double y, double a2, double b2, double s2) {
    var fit =
        new MolecularVolume(
            List.of(new AtomicGaussian(0, 6, xyz(x, y, 0))), List.of(), List.of(), List.of());
    var actual = v.getTotalAtomOverlap(new double[6], fit);
    double a = overlap(a2), b = overlap(b2), s = role * overlap(s2);
    assertEquals(s, actual[1], 1.27e-5 * Math.abs(s));
    assertEquals(Math.max(0, a + b + s), actual[0], 1.27e-5 * (a + b + Math.abs(s)));
    if (a + b + s < -1) assertEquals(0, actual[0]);
  }

  @Test
  void signedMomentsAndOverlap() {
    for (int sign : ROLES) {
      var v = volume(0, sign);
      var g = sphere(v);
      assertEquals(sign, g.getRole());
      assertEquals(2 * Math.sqrt(2), g.calculateHeight(), 1e-11);
      assertEquals(ALPHA, g.calculateWidth(), 1e-14);
      assertEquals(4 * Math.PI * Math.pow(1.77f, 3) / 3, g.getVolume(), 1e-12);
      double w = 2 + sign;
      check(v.getCOM(), 2 * sign / w, 1, 0);
      var q = v.getCovarianceMatrix();
      assertArrayEquals(new double[] {4 * sign / w, 2 * sign / w, 0}, q.getArray()[0], 1e-12);
      assertArrayEquals(new double[] {2 * sign / w, (4 + sign) / w, 0}, q.getArray()[1], 1e-12);
      score(v, sign, 2, 1, 5, 5, 0);
      score(v, sign, 0, 0, 0, 4, 5);
      score(v, sign, 6, 1, 37, 37, 16);
      g.rotateShift(new Matrix(TURN));
      check(g.getCenter(), -1, 2, 0);
      g.addShift(xyz(1, 0, 0));
      g.translateRef(xyz(2, 0, -1));
      check(g.getCenter(), 2, 2, -1);
      check(g.getShiftVector(), 0, 2, 0);
      v.updateAtomIndeces(new int[] {1, 0});
      assertEquals(1, g.getAtomId());
      g.updateCoordinates(pair(5));
      check(g.getCenter(), 5, 4, 0);
      g.updateCoordinates(new Conformer(pair(6)));
      check(g.getCenter(), 6, 4, 0);
    }
  }

  @Test
  void fullEncoding() {
    for (int sign : ROLES) {
      var v = volume(4, sign);
      var mol = pair(4);
      for (var g :
          List.of(
              VolumeGaussian.fromString(sphere(v).encode(), mol),
              sphere(MolecularVolume.decodeFull(v.encodeFull(), mol)))) {
        assertEquals(0, g.getAtomId());
        assertEquals(6, g.getAtomicNo());
        assertEquals(sign, g.getRole());
        check(g.getReferenceVector(), 4, 0, 0);
        assertTrue(g.getShiftVector().distance(xyz(2, 1, 0)) < 0.0005);
        assertTrue(g.getCenter().distance(xyz(6, 1, 0)) < 0.0005);
      }
    }
  }

  // volumegaussian-001
  @Test
  void coordinateUpdates() {
    for (int sign : ROLES) {
      var m = pair(4);
      var conf = new Conformer(m);
      var a = volume(1, sign);
      a.update(m);
      var b = volume(1, sign);
      b.update(conf);
      var c = new MolecularVolume(volume(1, sign), conf);
      var d = volume(1, sign);
      sphere(d).updateCoordinates(m.getAtomCoordinates());
      m.setAtomX(0, 99);
      conf.getCoordinates(0).x = 99;
      for (var v : List.of(a, b, c, d)) {
        check(sphere(v).getReferenceVector(), PIN ? 1 : 4, 0, 0);
        check(sphere(v).getShiftVector(), 2, 1, 0);
        check(sphere(v).getCenter(), PIN ? 4 : 6, PIN ? 0 : 1, 0);
        if (v != d) score(v, sign, 6, 1, 5, 5, PIN ? 5 : 0);
      }
    }
    orientation(true);
  }

  // volumegaussian-002
  @Test
  void settersAndCoordinateDecoding() {
    for (int sign : ROLES) {
      var template = volume(1, sign);
      var other = volume(4, sign);
      sphere(other).addShift(xyz(0, -1, 1));
      var v = MolecularVolume.decodeCoordsOnly(other.encodeCoordsOnly(), template);
      var g = sphere(v);
      assertEquals(sign, g.getRole());
      assertTrue(g.getReferenceVector().distance(xyz(4, 0, 0)) < 0.001);
      assertTrue(g.getShiftVector().distance(xyz(2, 0, 1)) < 0.0005);
      if (PIN) check(g.getCenter(), 3, 1, 0);
      else assertTrue(g.getCenter().distance(xyz(6, 0, 1)) < 0.0015);
      check(sphere(template).getCenter(), 3, 1, 0);
      g = sphere(template);
      g.setReferenceVector(xyz(4, 0, 0));
      check(g.getCenter(), PIN ? 3 : 6, 1, 0);
      g.setShiftVector(xyz(1, 0, 0));
      check(g.getCenter(), PIN ? 3 : 5, PIN ? 1 : 0, 0);
      score(template, sign, 5, 0, 16, 20, PIN ? 5 : 0);
    }
  }

  // volumegaussian-003
  @Test
  void independentCopies() {
    for (int sign : ROLES) {
      var v = volume(1, sign);
      var g = sphere(v);
      g.setHeight(4.5);
      g.setWeight(0.7);
      var c = new MolecularVolume(v);
      var h = sphere(c);
      assertEquals(sign, h.getRole());
      assertEquals(0.7, h.getWeight());
      assertEquals(PIN ? 2.82842712475 : 4.5, h.getHeight());
      assertNotSame(g.getReferenceVector(), h.getReferenceVector());
      assertNotSame(g.getShiftVector(), h.getShiftVector());
      c.transform(new Translation(3, 4, 5));
      check(h.getCenter(), 6, 5, 5);
      check(g.getCenter(), PIN ? 6 : 3, PIN ? 5 : 1, PIN ? 5 : 0);
      check(v.getAtomicGaussians().get(0).getCenter(), 1, 0, 0);
      check(g.getReferenceVector(), 1, 0, 0);
    }
  }

  // volumegaussian-004
  @Test
  void rigidTransform() {
    for (int sign : ROLES) {
      var v = volume(1, sign);
      var g = sphere(v);
      v.transform(new Rotation(TURN));
      v.transform(new Translation(4, 5, 0));
      check(g.getCenter(), 3, 8, 0);
      check(g.getReferenceVector(), PIN ? 1 : 4, PIN ? 0 : 6, 0);
      check(g.getShiftVector(), PIN ? 2 : -1, PIN ? 1 : 2, 0);
      score(v, sign, 3, 8, 5, 5, 0);
      g.addShift(xyz(0, 0, 0));
      check(g.getCenter(), 3, PIN ? 1 : 8, 0);
      score(v, sign, 3, 8, 5, 5, PIN ? 49 : 0);

      var shared = new MolecularVolume(pair(1));
      var anchor = shared.getAtomicGaussians().get(0).getCenter();
      var h = new VolumeGaussian(0, 6, anchor, xyz(2, 1, 0), sign);
      shared.getVolumeGaussians().add(h);
      shared.transform(new Translation(3, 4, 0));
      check(anchor, 4, 4, 0);
      check(h.getReferenceVector(), 4, 4, 0);
      check(h.getCenter(), 6, 5, 0);
      shared.transform(new Scaling(2));
      check(h.getCenter(), 12, 10, 0);
      check(h.getReferenceVector(), 8, 8, 0);
      check(h.getShiftVector(), PIN ? 2 : 4, PIN ? 1 : 2, 0);
    }
    orientation(false);
  }

  private static void orientation(boolean withConformer) {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.ensureHelperArrays(StereoMolecule.cHelperNeighbours);
    var points = new Coordinates[] {xyz(1, 2, 3), xyz(2, 1, 3), xyz(3, 2, 4), xyz(4, 1, 5)};
    for (int i = 0; i < 4; i++) m.getAtomCoordinates(i).set(points[i]);
    var v = new MolecularVolume(m);
    var g = new VolumeGaussian(0, 6, new Coordinates(points[0]), xyz(2, 1, 0), 1);
    v.getVolumeGaussians().add(g);
    var rot = v.preProcess(withConformer ? new Conformer(m) : null);
    var a = v.getAtomicGaussians().get(0).getCenter();
    var s = xyz(2, 1, 0);
    rot.apply(s);
    // Signed mean of the five input points is (2.6,1.8,3.6).
    var ref = PIN ? xyz(-1.6, 0.2, -0.6) : a;
    check(g.getReferenceVector(), ref.x, ref.y, ref.z);
    check(g.getShiftVector(), s.x, s.y, s.z);
    check(g.getCenter(), ref.x + s.x, ref.y + s.y, ref.z + s.z);
    if (!PIN) check(v.getCOM(), 0, 0, 0);
    checkAnchorSweep(withConformer);
  }

  private static void checkAnchorSweep(boolean withConformer) {
    Random r = new Random(164);
    for (int i = 0; i < 512; i++) {
      var m = new SmilesParser().parseMolecule("CCCCC");
      m.ensureHelperArrays(StereoMolecule.cHelperNeighbours);
      for (int j = 0; j < 5; j++)
        m.getAtomCoordinates(j).set(xyz(r.nextGaussian(), r.nextGaussian(), r.nextGaussian()));
      var v = new MolecularVolume(m);
      var anchor = new Coordinates(m.getAtomCoordinates(0));
      var g = new VolumeGaussian(0, 6, anchor, xyz(.5, .7, .9), ROLES[1 - i % 2]);
      v.getVolumeGaussians().add(g);
      var centered = anchor.subC(v.getCOM());
      v.preProcess(withConformer ? new Conformer(m) : null);
      var a = v.getAtomicGaussians().get(0).getCenter();
      var ref = PIN ? centered : a;
      check(g.getReferenceVector(), ref.x, ref.y, ref.z);
      assertEquals(Math.sqrt(1.55), g.getCenter().distance(ref), 1e-10);
      // The last half-turn can be missing from the returned matrix (shape-007).
      // The direct path can be checked against the actual atoms regardless of that matrix.
      if (!withConformer && !PIN) {
        assertEquals(0, v.getCOM().dist(), 1e-10);
        for (int j = 0; j < 5; j++) {
          double before =
              xyz(.5, .7, .9).addC(m.getAtomCoordinates(0)).distance(m.getAtomCoordinates(j));
          assertEquals(
              before, g.getCenter().distance(v.getAtomicGaussians().get(j).getCenter()), 1e-10);
        }
      }
    }
  }
}
