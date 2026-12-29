import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PharmacophoreVectorTest {
  private static final boolean PIN = true;
  private static final double EPS = 2e-14;
  private static final double[][] TURN = {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}};
  private static final Rotation R = new Rotation(TURN);
  private static final Translation T = new Translation(2, -4, 3);

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, EPS);
  }

  private static StereoMolecule axis(int element, int end) {
    var m = new StereoMolecule();
    m.addAtom(element);
    m.addAtom(end);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    m.setAtomX(1, 1.);
    return m;
  }

  private static DonorPoint donor() {
    return new DonorPoint(axis(8, 1), 0, 1, 7);
  }

  private static PPGaussian pg() {
    return new PPGaussian(8, donor());
  }

  private static ExitVectorPoint exit(int label) {
    var m = axis(6, 0);
    m.setAtomCustomLabel(1, "" + label);
    return new ExitVectorPoint(m, 0, 1);
  }

  private static TransformationSequence sequence(Transformation... transforms) {
    var result = new TransformationSequence();
    for (var t : transforms) result.addTransformation(t);
    return result;
  }

  private static ShapeVolume single(PPGaussian g) {
    var v = new ShapeVolume();
    v.addAtomVolume(new AtomicGaussian(0, 6, new Coordinates(0, 0, 0)));
    v.addPharmacophorePoint(g);
    return v;
  }

  @Test
  void exitCopy() {
    for (int label : new int[] {1, 17, 103}) {
      var e = exit(label);
      assertEquals(label, e.getConnectionID());
      var volume = single(new PPGaussian(6, e));
      volume.getCOM();
      var g = new ShapeVolume(volume).getExitVectorGaussians().getFirst();
      for (var copy :
          List.of(new ExitVectorPoint(e), e.copyPharmacophorePoint(), g.getPharmacophorePoint())) {
        assertEquals(PIN ? 0 : label, ((ExitVectorPoint) copy).getConnectionID());
        assertEquals("e 0 1", copy.encode());
        copy.applyTransformation(R);
        xyz(copy.getDirectionality(), 0, 1, 0);
        xyz(e.getDirectionality(), 1, 0, 0);
      }
    }
  }

  @Test
  void exitFields() {
    var m = axis(6, 0);
    m.setAtomCustomLabel(1, "42");
    var point = ExitVectorPoint.fromString("e 0 1", m);
    assertEquals(42, point.getConnectionID());
    assertArrayEquals(new int[] {0, 1}, point.getAtomIndices());
    assertEquals(PharmacophoreCalculator.EXIT_VECTOR_ID, point.getFunctionalityIndex());
    xyz(point.getCenter(), 0, 0, 0);
    xyz(point.getRotatedDirectionality(TURN, .5), 0, .5, 0);
    assertEquals(1., point.getSimilarity(exit(2)));
    assertEquals(0., point.getSimilarity(donor()));
    point.updateAtomIndices(new int[] {1, 0});
    point.updateCoordinates(m.getAtomCoordinates());
    xyz(point.getCenter(), 1, 0, 0);
    xyz(point.getDirectionality(), -1, 0, 0);
    assertEquals("e 1 0", point.encode());
    assertEquals(42, point.getConnectionID());
    assertEquals(0, ((ExitVectorPoint) exit(0).copyPharmacophorePoint()).getConnectionID());
  }

  @Test
  void aliphaticEncoding() {
    var m = axis(6, 6);
    var p = new AliphaticPoint(m, 0, List.of(0, 1));
    assertEquals(PIN ? "r 0 0 1" : "l 0 0 1", p.encode());
    var g = new PPGaussian(6, p);
    g.setWeight(.75);
    var restored = PPGaussian.fromString(g.encode(), m);
    assertEquals(.75, restored.getWeight());
    var q = restored.getPharmacophorePoint();
    assertEquals(PIN ? AromRingPoint.class : AliphaticPoint.class, q.getClass());
    assertEquals(
        PIN ? PharmacophoreCalculator.AROM_RING_ID : PharmacophoreCalculator.LIPO_ID,
        q.getFunctionalityIndex());
    assertEquals(PIN ? 0. : 1., restored.getInteractionSimilarity(g));
    xyz(restored.getCenter(), .5, 0, 0);
  }

  @Test
  void groupedPoints() {
    var m = axis(6, 6);
    var atoms = new ArrayList<>(List.of(0, 1));
    var a = new AliphaticPoint(m, 0, atoms);
    assertEquals(List.of(0, 1), a.getAtoms());
    xyz(a.getCenter(), .5, 0, 0);
    var b = AliphaticPoint.fromString(a.encode(), m);
    assertEquals(1., a.getSimilarity(b));
    assertEquals(PharmacophoreCalculator.LIPO_ID, a.getFunctionalityIndex());
    var ring = PharmacophorePointFactory.fromString("r 0 0 1", m);
    assertInstanceOf(AromRingPoint.class, ring);
    assertEquals("r 0 0 1", ring.encode());
    assertEquals(0., a.getSimilarity(ring));
    assertEquals(0., ring.getSimilarity(a));
    for (IPharmacophorePoint p : List.of(a, ring)) {
      var copy = p.copyPharmacophorePoint();
      assertEquals(1., copy.getVectorSimilarity(p));
      assertEquals(1., copy.getSimilarity(p));
      copy.updateAtomIndices(new int[] {1, 0});
      assertEquals(1, copy.getCenterID());
      assertArrayEquals(new int[] {1, 0}, copy.getAtomIndices());
      assertArrayEquals(new int[] {0, 1}, p.getAtomIndices());
      copy.updateCoordinates(
          new Coordinates[] {new Coordinates(0, 2, 0), new Coordinates(0, 4, -2)});
      xyz(copy.getCenter(), 0, 3, -1);
      xyz(p.getCenter(), .5, 0, 0);
    }
    assertNull(PharmacophorePointFactory.fromString("?", m));
  }

  @Test
  void aliphaticRotation() {
    var m = axis(6, 6);
    var a = new AliphaticPoint(m, 1, List.of(1));
    var g = new PPGaussian(6, a);
    var ref = pg();
    var rotation = g.getRotatedDirectionality(TURN, 1.);
    if (PIN) {
      assertNull(rotation);
      assertThrows(
          NullPointerException.class,
          () -> single(ref).getTotalPPOverlap(new double[6], single(g)));
    } else {
      assertNotSame(a.getDirectionality(), rotation);
      xyz(rotation, 1, 0, 0);
      double direct = ref.getSimilarity(g) * ref.getVolumeOverlap(g);
      assertTrue(direct > 0);
      assertEquals(direct, single(ref).getTotalPPOverlap(new double[6], single(g)), EPS);
    }
  }

  @Test
  void similarity() {
    var m = axis(6, 6);
    for (var p :
        List.of(
            new ChargePoint(m, 0, List.of(), 1),
            new AromRingPoint(m, 0, List.of(0, 1)),
            new SimplePharmacophorePoint(
                1, new Coordinates(1, 0, 0), IPharmacophorePoint.Functionality.DONOR))) {
      var rotated = p.getRotatedDirectionality(TURN, .25);
      xyz(rotated, 1, 0, 0);
      assertNotSame(rotated, p.getDirectionality());
      assertEquals(1., p.getVectorSimilarity(p, new Coordinates(-1, 0, 0)));
    }
    var g = pg();
    assertEquals(1., g.getInteractionSimilarity(pg()));
    assertEquals(0., g.getInteractionSimilarity(new PPGaussian(6, exit(4))));
    for (double c : new double[] {-1., 0., .6, 1.}) {
      var d = new Coordinates(c, Math.sqrt(1 - c * c), 0);
      assertEquals(Math.max(0, c), g.getVectorSimilarity(pg(), d), EPS);
      assertEquals((2 + Math.max(0, c)) / 3, g.getSimilarity(pg(), d), EPS);
    }
    assertEquals(1., g.getVectorSimilarity(pg()), EPS);
  }

  @Test
  void sequenceDirection() {
    for (IPharmacophorePoint point :
        List.of(donor(), exit(1), new AcceptorPoint(axis(6, 8), 1, List.of(0), 3))) {
      var nested = sequence(T, sequence(R));
      var direct = point.copyPharmacophorePoint();
      direct.applyTransformation(nested);
      var wrapper = new PPGaussian(6, point.copyPharmacophorePoint());
      wrapper.transform(nested);
      for (var p : List.of(direct, wrapper.getPharmacophorePoint())) {
        xyz(p.getCenter(), 4, 2 + point.getCenter().x, 3);
        xyz(p.getDirectionality(), PIN ? 1 : 0, PIN ? 0 : 1, 0);
      }
      var doubled = point.copyPharmacophorePoint();
      doubled.applyTransformation(sequence(sequence(new Scaling(2)), R));
      xyz(doubled.getDirectionality(), PIN ? 1 : 0, PIN ? 0 : 2, 0);
    }
  }

  @Test
  void separateTransforms() {
    var d = donor();
    assertEquals(7, d.getInteractionClass());
    xyz(d.getCenter(), 1, 0, 0);
    d.applyTransformation(T);
    xyz(d.getCenter(), 3, -4, 3);
    xyz(d.getDirectionality(), 1, 0, 0);
    d.applyTransformation(R);
    xyz(d.getCenter(), 4, 3, 3);
    xyz(d.getDirectionality(), 0, 1, 0);
    var equivalent = pg();
    equivalent.transform(sequence(T, R));
    xyz(equivalent.getCenter(), 4, 3, 3);
    xyz(equivalent.getPharmacophorePoint().getDirectionality(), 0, 1, 0);
    equivalent.transform(sequence());
    xyz(equivalent.getCenter(), 4, 3, 3);
    var v = single(pg());
    v.transform(T);
    v.transform(R);
    xyz(v.getAtomicGaussians().getFirst().getCenter(), 4, 2, 3);
    xyz(v.getPPGaussians().getFirst().getCenter(), 4, 3, 3);
    assertEquals(1., d.getVectorSimilarity(equivalent.getPharmacophorePoint()), EPS);
  }

  @Test
  void absentNeighbours() {
    var m = axis(6, 7);
    for (boolean setter : new boolean[] {false, true}) {
      var charge = new ChargePoint(m, 1, setter ? new ArrayList<>() : null, -1);
      if (setter) charge.setNeighbours(null);
      charge.updateCoordinates(m.getAtomCoordinates());
      xyz(charge.getCenter(), 1, 0, 0);
      assertNull(charge.getNeighbours());
      if (PIN) {
        assertThrows(NullPointerException.class, charge::encode);
        assertThrows(NullPointerException.class, charge::copyPharmacophorePoint);
        assertThrows(NullPointerException.class, () -> charge.updateAtomIndices(new int[] {1, 0}));
      } else {
        assertEquals("i 1 -1", charge.encode());
        var copy = charge.copyPharmacophorePoint();
        assertEquals("i 1 -1", copy.encode());
        charge.updateAtomIndices(new int[] {1, 0});
        assertEquals("i 0 -1", charge.encode());
        assertEquals(1, copy.getCenterID());
      }
    }
  }

  @Test
  void charges() {
    var m = axis(6, 7);
    assertThrows(IllegalArgumentException.class, () -> new ChargePoint(m, 0, List.of(), 0));
    var negative = new ChargePoint(m, 0, List.of(), -1);
    assertEquals("i 0 -1", negative.encode());
    assertEquals(PharmacophoreCalculator.CHARGE_NEG_ID, negative.getFunctionalityIndex());
    var plus = new ChargePoint(m, 1, new ArrayList<>(List.of(0)), 2);
    assertEquals(2, plus.getCharge());
    assertEquals(1, plus.getChargeAtom());
    assertEquals(PharmacophoreCalculator.CHARGE_POS_ID, plus.getFunctionalityIndex());
    xyz(plus.getCenter(), .5, 0, 0);
    assertEquals(0., plus.getSimilarity(negative));
    assertEquals(0., plus.getSimilarity(donor()));
    var q = (ChargePoint) PharmacophorePointFactory.fromString("i 1 2 0", m);
    assertEquals(1., plus.getSimilarity(q));
    assertEquals("i 1 2 0", q.encode());
    var copy = new ChargePoint(q);
    copy.updateAtomIndices(new int[] {1, 0});
    assertEquals("i 0 2 1", copy.encode());
    assertEquals("i 1 2 0", q.encode());
    copy.setNeighbours(new ArrayList<>());
    copy.setChargeAtom(1);
    copy.updateCoordinates(m.getAtomCoordinates());
    xyz(copy.getCenter(), 1, 0, 0);
  }

  @Test
  void centerLifetime() {
    var source = pg();
    for (boolean setter : new boolean[] {false, true}) {
      var g = setter ? pg() : new PPGaussian(source);
      if (setter) g.setCenter(new Coordinates(1, 0, 0));
      var v = single(g);
      v.translateToCOM(new Coordinates(-2, 0, 0));
      xyz(g.getCenter(), 3, 0, 0);
      xyz(g.getPharmacophorePoint().getCenter(), PIN ? 1 : 3, 0, 0);
      v.transform(new Translation(1, 0, 0));
      xyz(g.getCenter(), PIN ? 2 : 4, 0, 0);
      xyz(source.getCenter(), 1, 0, 0);
    }
  }

  @Test
  void coordinateUpdate() {
    var g = pg();
    var p = g.getPharmacophorePoint();
    assertEquals("d 0 1 7", p.encode());
    assertSame(g.getCenter(), p.getCenter());
    assertArrayEquals(new int[] {0, 1}, p.getAtomIndices());
    var m = axis(8, 1);
    var copy = PPGaussian.fromString(g.encode(), m);
    assertEquals(g.encode(), copy.encode());
    assertEquals(1, copy.getAtomId());
    copy.updateAtomIndeces(new int[] {1, 0});
    assertArrayEquals(new int[] {1, 0}, copy.getPharmacophorePoint().getAtomIndices());
    assertEquals(0, copy.getAtomId());
    copy.updateCoordinates(m.getAtomCoordinates());
    xyz(copy.getCenter(), 0, 0, 0);
    xyz(copy.getPharmacophorePoint().getDirectionality(), -1, 0, 0);
    assertEquals(0., copy.getVectorSimilarity(g));
    copy.setAtomId(1);
    assertEquals(1, copy.getAtomId());
    var v = single(g);
    m.setAtomY(1, 1);
    v.update(m);
    xyz(g.getCenter(), 1, 1, 0);
    double c = Math.sqrt(.5);
    xyz(p.getDirectionality(), c, c, 0);
    v.translateToCOM(new Coordinates(1, 0, 0));
    g.transform(T);
    xyz(g.getCenter(), 2, -3, 3);
  }

  @Test
  void lazyCopy() {
    var v = single(pg());
    if (PIN) assertThrows(NullPointerException.class, () -> new ShapeVolume(v));
    else {
      var copy = new ShapeVolume(v);
      xyz(copy.getCOM(), 0, 0, 0);
      assertEquals(1, copy.getPPGaussians().size());
      copy.transform(T);
      xyz(copy.getCOM(), 2, -4, 3);
      xyz(v.getCOM(), 0, 0, 0);
      assertTrue(new ShapeVolume(new ShapeVolume()).getAtomicGaussians().isEmpty());
    }
  }

  @Test
  void preparedCopy() {
    var v = single(pg());
    v.addAtomVolume(new AtomicGaussian(1, 6, new Coordinates(2, -4, 6)));
    xyz(v.getCOM(), 1, -2, 3);
    var copy = new ShapeVolume(v);
    assertNotSame(v.getPPGaussians().getFirst(), copy.getPPGaussians().getFirst());
    xyz(copy.getCOM(), 1, -2, 3);
    copy.transform(R);
    xyz(copy.getCOM(), 2, 1, 3);
    xyz(v.getCOM(), 1, -2, 3);
    xyz(v.getPPGaussians().getFirst().getCenter(), 1, 0, 0);
    xyz(copy.getPPGaussians().getFirst().getCenter(), 0, 1, 0);
  }

  private static AromRingPoint ring() {
    var mol = new SmilesParser().parseMolecule("c1ccccc1");
    var rings =
        PharmacophoreCalculator.getPharmacophorePoints(mol).stream()
            .filter(AromRingPoint.class::isInstance)
            .toList();
    assertEquals(1, rings.size());
    return (AromRingPoint) rings.get(0);
  }

  @Test
  void removeRings() {
    var a = ring();
    assertEquals(6, a.getAtomIndices().length);
    assertEquals(PharmacophoreCalculator.AROM_RING_ID, a.getFunctionalityIndex());
    var v = single(pg());
    var other = new PPGaussian(6, exit(8));
    v.addPharmacophorePoint(new PPGaussian(6, a));
    v.addPharmacophorePoint(other);
    v.addPharmacophorePoint(
        new PPGaussian(
            6,
            new SimplePharmacophorePoint(
                3, new Coordinates(), IPharmacophorePoint.Functionality.AROM_RING)));
    for (int i = 0; i < 2; i++) {
      v.removeRings();
      assertEquals(PIN ? 4 : 2, v.getPPGaussians().size());
      assertSame(other, v.getPPGaussians().get(PIN ? 2 : 1));
      assertEquals(1, v.getAtomicGaussians().size());
    }
  }

  @Test
  void nonRings() {
    var v = single(pg());
    v.addPharmacophorePoint(new PPGaussian(6, new AliphaticPoint(axis(6, 6), 1, List.of(0, 1))));
    var before = List.copyOf(v.getPPGaussians());
    v.removeRings();
    assertEquals(before, v.getPPGaussians());
    assertTrue(v.getExitVectorGaussians().isEmpty());
  }

  // The covariance matrix is diagonal with three distinct entries.
  private static ShapeVolume cloud(int sign) {
    var v = new ShapeVolume();
    int id = 0;
    if (sign == 0) {
      for (int x : new int[] {-3, 3})
        for (int y : new int[] {-2, 2})
          for (int z : new int[] {-1, 1})
            v.addAtomVolume(new AtomicGaussian(id++, 6, new Coordinates(x, y, z)));
    } else {
      for (double[] p :
          new double[][] {
            {-4 * sign, 0, 0}, {2 * sign, 1, 0}, {2 * sign, -1, 0}, {0, 0, .5}, {0, 0, -.5}
          }) v.addAtomVolume(new AtomicGaussian(id++, 6, new Coordinates(p[0], p[1], p[2])));
    }
    v.addPharmacophorePoint(pg());
    return v;
  }

  @Test
  void canonicalDirection() {
    var v = cloud(-1);
    var rot = v.createCanonicalOrientation(null).getArray();
    var g = v.getPPGaussians().getFirst();
    xyz(g.getCenter(), 1, 0, 0);
    xyz(g.getPharmacophorePoint().getDirectionality(), PIN ? -1 : 1, 0, 0);
    assertArrayEquals(new double[] {1, 0, 0}, rot[0], EPS);
  }

  @Test
  void symmetricReplay() {
    var v = cloud(0);
    var original =
        v.getAtomicGaussians().stream().map(a -> new Coordinates(a.getCenter())).toList();
    var replay = v.preProcess(null);
    for (int i = 0; i < original.size(); i++) {
      var q = original.get(i);
      replay.apply(q);
      var current = v.getAtomicGaussians().get(i).getCenter();
      xyz(current, PIN ? -q.x : q.x, PIN ? -q.y : q.y, q.z);
    }
  }

  @Test
  void canonicalControl() {
    var v = cloud(1);
    xyz(v.getCOM(), 0, 0, 0);
    var covariance = v.getCovarianceMatrix();
    assertEquals(4.8, covariance.get(0, 0), EPS);
    assertEquals(.4, covariance.get(1, 1), EPS);
    assertEquals(.1, covariance.get(2, 2), EPS);
    var original =
        v.getAtomicGaussians().stream().map(a -> new Coordinates(a.getCenter())).toList();
    var rot = v.createCanonicalOrientation(null);
    assertEquals(1., rot.det(), EPS);
    for (int i = 0; i < original.size(); i++) {
      var p = original.get(i);
      xyz(v.getAtomicGaussians().get(i).getCenter(), -p.x, -p.y, p.z);
    }
    var g = v.getPPGaussians().getFirst();
    xyz(g.getCenter(), -1, 0, 0);
    xyz(g.getPharmacophorePoint().getDirectionality(), -1, 0, 0);
    assertArrayEquals(new double[] {-1, 0, 0}, rot.getArray()[0], EPS);
  }

  @Test
  void acceptorDirections() {
    var m = new StereoMolecule();
    for (int z : new int[] {8, 6, 6, 6}) m.addAtom(z);
    m.setAtomX(1, -2);
    m.setAtomY(2, 3);
    m.setAtomZ(3, -4);
    double h = Math.sqrt(.5);
    for (int id : new int[] {0, 1, 2}) {
      var point = new AcceptorPoint(m, 0, new ArrayList<>(List.of(1, 2)), 9, id);
      var copy = (AcceptorPoint) PharmacophorePointFactory.fromString(point.encode(), m);
      assertEquals(9, copy.getInteractionClass());
      assertEquals(id, copy.getAcceptorID());
      xyz(copy.getDirectionality(), h, id == 2 ? h : -h, 0);
      assertEquals(1., point.getSimilarity(copy));
      assertEquals(0., point.getSimilarity(donor()));
      var map = new int[] {0, 2, 1, 3};
      copy.updateAtomIndices(map);
      copy.updateAtomIndices(map);
      assertEquals(point.encode(), copy.encode());
    }
    var point = new AcceptorPoint(m, 0, List.of(1, 2, 3), 7);
    double u = 1 / Math.sqrt(3);
    xyz(point.getDirectionality(), u, -u, u);
    xyz(point.getRotatedDirectionality(TURN, 2), 2 * u, 2 * u, 2 * u);
    assertEquals(PharmacophoreCalculator.ACCEPTOR_ID, point.getFunctionalityIndex());
    assertArrayEquals(new int[] {0}, point.getAtomIndices());
  }

  @Test
  void directionalOverlap() {
    var ref = single(pg());
    var fit = single(pg());
    double self = ref.getSelfPPOverlap();
    assertTrue(self > 0);
    assertEquals(self, ref.getTotalPPOverlap(new double[6], fit), EPS);
    // Rotate about the origin then translate the feature back onto the reference center.
    for (double z : new double[] {Math.PI / 3, Math.PI / 2, Math.PI}) {
      double[] step = {0, 0, z, 1 - Math.cos(z), -Math.sin(z), 0};
      double expected = (2 + Math.max(0, Math.cos(z))) / 3.;
      assertEquals(expected, ref.getTotalPPOverlap(step, fit) / self, EPS);
    }
    assertEquals(0, ref.getTotalPPOverlap(new double[] {0, 0, 0, 4, 0, 0}, fit));
    xyz(fit.getPPGaussians().getFirst().getCenter(), 1, 0, 0);
    xyz(fit.getPPGaussians().getFirst().getPharmacophorePoint().getDirectionality(), 1, 0, 0);
  }

  @Test
  void intrinsicSimilarity() {
    // The one-argument overload must use the partner's own direction.
    // Choose vectors of length five to give rational direction cosines.
    int[][] axes = {{5,0,0}, {-5,0,0}, {0,5,0}, {0,0,5}, {3,4,0}, {-3,0,4}, {0,-4,3}};
    var probes = new PPGaussian[axes.length];
    for (int i = 0; i < axes.length; i++) {
      var m = axis(8, 1);
      int[] v = axes[i];
      m.getAtomCoordinates(1).set(v[0]/5., v[1]/5., v[2]/5.);
      probes[i] = new PPGaussian(8, new DonorPoint(m, 0, 1, 7));
    }
    for (int i = 0; i < axes.length; i++) {
      for (int j = 0; j < axes.length; j++) {
        int chord2 = 0;
        for (int k = 0; k < 3; k++) {
          int d = axes[i][k] - axes[j][k];
          chord2 += d*d;
        }
        // Squared chord = 50(1 - cos theta). Negative cosines give no bonus.
        double expected = (100 + Math.max(0, 50 - chord2)) / 150.;
        assertEquals(expected, probes[i].getSimilarity(probes[j]), EPS);
      }
    }
  }

  @Test
  void chargeCopyMapping() {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 8, 8}) m.addAtom(z);
    m.addBond(0, 1, Molecule.cBondTypeDouble);
    m.addBond(0, 2, Molecule.cBondTypeSingle);
    m.setAtomCharge(2, -1);
    m.getAtomCoordinates(0).set(0, 3, 0);
    m.getAtomCoordinates(1).set(3, 0, 6);
    m.getAtomCoordinates(2).set(-6, 0, 3);
    var source = new ChargePoint(m, 2, new ArrayList<>(List.of(0, 1)), -1);
    for (int[] map : new int[][] {{1,2,0}, {2,0,1}, {0,2,1}}) {
      var copy = (ChargePoint) source.copyPharmacophorePoint();
      assertNotSame(copy.getCenter(), source.getCenter());
      xyz(copy.getCenter(), -1, 1, 3);
      copy.updateAtomIndices(map);
      assertEquals("i " + map[2] + " -1 " + map[0] + " " + map[1], copy.encode());
      assertEquals(-1, copy.getCharge());
      copy.getCenter().set(8, 7, 6);
      assertEquals("i 2 -1 0 1", source.encode());
      xyz(source.getCenter(), -1, 1, 3);
    }
  }
}
