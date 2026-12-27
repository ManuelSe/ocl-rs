import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.*;
import com.actelion.research.chem.alignment3d.transformation.Rotation;
import com.actelion.research.chem.alignment3d.transformation.Translation;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ShapeOptimizerTest {
  private static final boolean PIN = true;

  private static Coordinates xyz(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static PPGaussian marker(Coordinates c) {
    return new PPGaussian(
        6, new SimplePharmacophorePoint(0, c, IPharmacophorePoint.Functionality.NEG_CHARGE));
  }

  private static PheSASetting settings(int pmi, int triangle, boolean useTriangle) {
    var s = new PheSASetting();
    s.setNrOptimizationsPMI(pmi);
    s.setNrOptimizationsTriangle(triangle);
    s.setUseTriangle(useTriangle);
    return s;
  }

  @Test
  void settingsRoundTrip() {
    assertEquals("0.5_TANIMOTO_true_true_10_50", new PheSASetting().toString());
    var handler = new DescriptorHandlerShape(true);
    assertTrue(handler.getPreProcessTransformations().isEmpty());
    for (var mode : SimilarityMode.values())
      for (boolean directions : new boolean[] {false, true})
        for (boolean triangle : new boolean[] {false, true}) {
          var s = settings(2, 4, triangle);
          s.setSimMode(mode);
          s.setPpWeight(.25);
          s.setUseDirectionality(directions);
          var text = "0.25_" + mode.name() + "_" + directions + "_" + triangle + "_2_4";
          assertEquals(text, s.toString());
          var decoded = PheSASetting.fromString(text);
          assertEquals(mode, decoded.getSimMode());
          assertEquals(.25, decoded.getPpWeight());
          assertEquals(triangle, decoded.isUseTriangle());
          assertEquals(directions, decoded.isUseDirectionality());
          assertEquals(2, decoded.getNrOptimizationsPMI());
          assertEquals(4, decoded.getNrOptimizationsTriangle());
          handler.setPhesaSetting(decoded);
          assertSame(decoded, handler.getPhesaSetting());
        }
    assertThrows(
        IllegalArgumentException.class,
        () -> PheSASetting.fromString("0.25_MISSING_true_true_2_4"));
    assertThrows(
        NumberFormatException.class,
        () -> PheSASetting.fromString("0.25_TANIMOTO_true_true_2_bad"));
  }

  @Test
  void moleculeReconstruction() {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 8, 1, 1}) m.addAtom(z);
    m.addBond(0, 1, 2);
    m.addBond(0, 2, 1);
    m.addBond(0, 3, 1);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    Coordinates[] expected = {xyz(0, 0, 0), xyz(1.2, 0, 0), xyz(-.6, .9, 0), xyz(-.6, -.9, 0)};
    for (int i = 0; i < 4; i++) m.getAtomCoordinates(i).set(expected[i]);
    var first = new MolecularVolume(m);
    var offset = xyz(3, -2, 1);
    m.translate(offset.x, offset.y, offset.z);
    var second = new MolecularVolume(m);
    var shape = new PheSAMolecule(m, new ArrayList<>(List.of(first, second)));
    for (int i = 0; i < 2; i++) {
      var volume = shape.getVolumes().get(i);
      var copy = shape.getConformer(i);
      var indexed = shape.getConformerAsConformer(i);
      var direct = shape.getConformerAsConformer(volume);
      for (int j = 0; j < 4; j++) {
        var p = i == 0 ? expected[j] : expected[j].addC(offset);
        assertEquals(0, copy.getAtomCoordinates(j).distance(p), 1e-12);
        assertEquals(0, indexed.getCoordinates(j).distance(p), 1e-12);
        assertEquals(0, direct.getCoordinates(j).distance(p), 1e-12);
        direct.getCoordinates(j).x = 70;
        assertEquals(0, indexed.getCoordinates(j).distance(p), 1e-12);
      }
    }
    assertEquals(3, m.getAtomX(0));
    assertThrows(IndexOutOfBoundsException.class, () -> shape.getConformerAsConformer(2));
  }

  @Test
  void reusableReferenceFrame() {
    var ref = new SmilesParser().parseMolecule("CC(O)CC");
    ref.ensureHelperArrays(Molecule.cHelperCIP);
    // The oxygen is at the mean of the four carbon positions, so both centres coincide.
    var points =
        new Coordinates[] {
          xyz(1, -4, 5), xyz(3, -5, 6), xyz(3, -4, 5), xyz(4, -4, 4), xyz(4, -3, 5)
        };
    for (int i = 0; i < 5; i++) ref.getAtomCoordinates(i).set(points[i]);
    var optimizer = new PheSAAlignmentOptimizer(ref, .5);
    // A PMI half-turn starts at 3.14 rad. The largest radius is 2 Å.
    double halfTurnBound = 4 * Math.sin((Math.PI - 3.14) / 2);
    for (int n = 0; n < 4; n++) {
      var fit = new StereoMolecule(ref);
      for (int i = 0; i < 5; i++) {
        var c = fit.getAtomCoordinates(i);
        for (int j = 0; j < n; j++) c.set(c.y + 1, -c.x + 3, c.z - 5);
      }
      double score = optimizer.alignMoleculeInPlace(fit, null);
      assertTrue(score >= .99999 && score <= 1);
      for (int i = 0; i < 5; i++) {
        assertEquals(0, ref.getAtomCoordinates(i).distance(points[i]));
        assertTrue(fit.getAtomCoordinates(i).distance(points[i]) < halfTurnBound);
        for (int j = 0; j < i; j++)
          assertEquals(
              points[i].distance(points[j]),
              fit.getAtomCoordinates(i).distance(fit.getAtomCoordinates(j)),
              1e-12);
      }
    }
  }

  // Exit vector detection is disabled in PharmacophoreCalculator. Supply the points explicitly.
  private static PheSAMolecule shape(int exits, boolean carbonyl, boolean decode) {
    var m = new StereoMolecule();
    m.addAtom(6);
    for (int i = 0; i < 2; i++) {
      int atom = m.addAtom(0);
      m.addBond(0, atom, 1);
      m.setAtomCustomLabel(atom, Integer.toString(i + 1));
      m.getAtomCoordinates(atom).set(i == 0 ? 1.5 : -1.5, 0, 0);
    }
    if (carbonyl) {
      int o = m.addAtom(8);
      m.addBond(0, o, 2);
      m.getAtomCoordinates(o).set(0, 1.2, 0);
    } else {
      // Break ties between the initial orientations without moving the centroid.
      for (int sign : new int[] {-1, 1}) {
        int x = m.addAtom(6);
        m.addBond(0, x, 1);
        m.getAtomCoordinates(x).set(.5 * sign, 1.25 * sign, .75 * sign);
      }
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var v = new MolecularVolume(m);
    assertTrue(v.getExitVectorGaussians().isEmpty());
    if (carbonyl) assertEquals(2, v.getPPGaussians().size());
    else v.addPharmacophorePoint(marker(new Coordinates()));
    for (int i = 0; i < exits; i++)
      v.addPharmacophorePoint(new PPGaussian(6, new ExitVectorPoint(m, 0, i + 1)));
    if (decode) v = MolecularVolume.decodeFull(v.encodeFull(), m);
    assertEquals(exits, v.getExitVectorGaussians().size());
    return new PheSAMolecule(m, v);
  }

  private static double[] align(
      int a, int b, boolean carbonyl, boolean decode, PheSASetting settings) {
    var ref = shape(a, carbonyl, decode);
    var fit = shape(b, carbonyl, decode);
    var output = new StereoMolecule[2];
    var initial = fit.getVolumes().get(0).getAtomicGaussians();
    double distance = initial.get(1).getCenter().distance(initial.get(2).getCenter());
    if (decode) {
      // Each vector has range 1.5 Å. Allow one 13-bit bin per component.
      for (int i = 1; i <= 2; i++)
        assertTrue(
            initial.get(i).getCenter().distance(fit.getMolecule().getAtomCoordinates(i)) < .00032);
    } else assertEquals(3, distance);
    var result = PheSAAlignmentOptimizer.align(ref, fit, output, settings, null);
    assertEquals(4, result.length);
    assertNotSame(ref.getMolecule(), output[0]);
    assertNotSame(fit.getMolecule(), output[1]);
    for (var mol : output) {
      assertEquals(carbonyl ? 4 : 5, mol.getAllAtoms());
      assertEquals("1", mol.getAtomCustomLabel(1));
      assertEquals("2", mol.getAtomCustomLabel(2));
      assertEquals(distance, mol.getAtomCoordinates(1).distance(mol.getAtomCoordinates(2)), 1e-12);
    }
    for (var g : ref.getVolumes().get(0).getExitVectorGaussians()) assertEquals(10, g.getWeight());
    for (var g : fit.getVolumes().get(0).getExitVectorGaussians()) assertEquals(1, g.getWeight());
    return result;
  }

  @Test
  void matchedAndReversed() {
    for (int n = 0; n <= 2; n++) {
      assertArrayEquals(
          new double[] {1, 1, 1, 0}, align(n, n, false, false, new PheSASetting()), 1e-12);
      for (boolean decode : new boolean[] {false, true}) {
        double[] r = align(n, n, true, decode, new PheSASetting());
        assertTrue(r[0] > .5 && r[0] <= 1);
        assertEquals((r[1] + r[2]) / 2, r[0], 1e-12);
        for (int other = 0; other <= 2; other++)
          if (n > 0 && n != other) {
            assertArrayEquals(new double[4], align(n, other, true, decode, new PheSASetting()));
          }
      }
    }
  }

  // phesaopt-001
  @Test
  void fitOnlyExits() {
    for (int exits : new int[] {1, 2}) {
      // All feature centres coincide. Cancel the common Gaussian integral.
      double cross = 1 + exits, self = exits == 1 ? 4 : 8;
      for (var mode : SimilarityMode.values())
        for (double weight : new double[] {0, .5, 1}) {
          var s = new PheSASetting();
          s.setSimMode(mode);
          s.setPpWeight(weight);
          double denom =
              switch (mode) {
                case TANIMOTO -> 1 + self - cross;
                case TVERSKY -> .05 + .95 * self;
                case REFTVERSKY -> .95 + .05 * self;
              };
          double pp = Math.min(1, cross / denom);
          double[] legacy = {1 - weight + weight * pp, pp, 1, 0};
          assertArrayEquals(PIN ? legacy : new double[4], align(0, exits, false, false, s), 1e-12);
          assertArrayEquals(new double[4], align(exits, 0, false, false, s));
        }
      for (boolean decode : new boolean[] {false, true}) {
        var result = align(0, exits, true, decode, new PheSASetting());
        if (PIN) assertTrue(result[0] > .75 && result[0] < 1);
        else assertArrayEquals(new double[4], result);
      }
      var h = new DescriptorHandlerShape(true);
      double expected = PIN ? (1 + cross / (1 + self - cross)) / 2 : 0;
      assertEquals(
          (float) expected, h.getSimilarity(shape(0, false, false), shape(exits, false, false)));
      assertEquals(expected, h.getPreviousPheSAResult()[0], 1e-12);
      assertEquals(2, h.getPreviousAlignment().length);
    }
  }

  private static ShapeVolume cloud() {
    var v = new ShapeVolume();
    v.addAtomVolume(new AtomicGaussian(0, 6, new Coordinates()));
    for (var c : new Coordinates[] {xyz(3, 0, 0), xyz(1, 3, 0), xyz(-1, -3, 0)})
      v.addPharmacophorePoint(marker(c));
    v.calcCOM();
    return v;
  }

  private static void proposals(int available, PheSASetting s, int pmi, int triangle) {
    var results =
        PheSAAlignmentOptimizer.createAlignmentSolutions(
            List.of(cloud()), Collections.nCopies(available, cloud()), s, null);
    assertEquals(pmi + triangle, results.size());
    int p = 0, t = 0;
    for (var r : results) {
      assertEquals(0, r.getRefConformerIndex());
      assertEquals(1, r.getSimilarity(), 1e-12);
      assertArrayEquals(new double[] {1, 1, 1, 0}, r.getSimilarityContributions(), 1e-12);
      var step = r.getTransform().getTransformations().get(0);
      if (step instanceof Translation) assertEquals(t++, r.getConformerIndex());
      else {
        assertInstanceOf(Rotation.class, step);
        assertEquals(p++, r.getConformerIndex());
      }
    }
    assertEquals(pmi, p);
    assertEquals(triangle, t);
  }

  @Test
  void availabilityAndZero() {
    proposals(0, new PheSASetting(), 0, 0);
    proposals(3, settings(4, 5, true), 3, 3);
    proposals(3, settings(3, 3, true), 3, 3);
    proposals(3, settings(Integer.MAX_VALUE, Integer.MAX_VALUE, true), 3, 3);
    proposals(3, settings(3, 3, false), 3, 0);
    proposals(4, settings(0, 0, true), 1, 1);
    proposals(4, settings(0, -1, false), 1, 0);
    proposals(4, settings(-1, 0, true), 0, 1);
    proposals(4, settings(-1, -1, true), 0, 0);
    assertArrayEquals(
        new double[] {1, 1, 1, 0}, align(0, 0, false, false, settings(0, 0, false)), 1e-12);
    var ranked =
        PheSAAlignmentOptimizer.alignToNegRecImg(
            cloud(), Collections.nCopies(22, cloud()), settings(22, 0, false), null);
    assertEquals(20, ranked.size());
    for (int i = 0; i < 20; i++) assertEquals(i, ranked.get(i).getConformerIndex());
  }

  private static ShapeVolume tetrahedron(double stretch, double theta) {
    var v = new ShapeVolume();
    int i = 0;
    for (double[] a : new double[][] {{-2, 0, 0}, {0, -1, 1}, {1, 0, -1}, {1, 1, 0}}) {
      double x = a[0] * stretch, y = a[1];
      var c =
          xyz(
              x * Math.cos(theta) - y * Math.sin(theta),
              x * Math.sin(theta) + y * Math.cos(theta),
              a[2]);
      v.addAtomVolume(new AtomicGaussian(i++, 6, c));
    }
    v.addPharmacophorePoint(marker(new Coordinates()));
    v.calcCOM();
    return v;
  }

  // Cancel the common carbon Gaussian prefactor when taking the Tanimoto ratio.
  private static double overlap(List<Coordinates> a, List<Coordinates> b) {
    double alpha = 2.41798793102 / Math.pow(1.77f, 2);
    double sum = 0;
    for (var u : a)
      for (var v : b) {
        double dx = u.x - v.x, dy = u.y - v.y, dz = u.z - v.z;
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < 3.2 * 3.2) sum += Math.exp(-alpha * d2 / 2);
      }
    return sum;
  }

  private static double score(ShapeVolume ref, ShapeVolume fit, AlignmentResult returned) {
    var a = ref.getAtomicGaussians().stream().map(AtomicGaussian::getCenter).toList();
    var b = fit.getAtomicGaussians().stream().map(g -> new Coordinates(g.getCenter())).toList();
    if (returned != null) b.forEach(returned.getTransform()::apply);
    double ab = overlap(a, b);
    return ab / (overlap(a, a) + overlap(b, b) - ab);
  }

  // phesaopt-002
  @Test
  void positiveCounts() {
    proposals(3, settings(1, 1, true), PIN ? 2 : 1, PIN ? 2 : 1);
    proposals(3, settings(1, 2, true), PIN ? 2 : 1, PIN ? 3 : 2);
    proposals(3, settings(2, 1, false), PIN ? 3 : 2, 0);
    proposals(56, new PheSASetting(), PIN ? 11 : 10, PIN ? 51 : 50);
    proposals(102, settings(20, 100, true), PIN ? 21 : 20, PIN ? 101 : 100);
    for (int n : new int[] {1, 2}) {
      var s = settings(n, 0, false);
      s.setPpWeight(0);
      var ref = tetrahedron(1, 0);
      var fits = List.of(tetrahedron(1.1, 0), tetrahedron(1, .5));
      assertTrue(score(ref, fits.get(0), null) > score(ref, fits.get(1), null));
      var r = PheSAAlignmentOptimizer.createAlignmentSolutions(List.of(ref), fits, s, null);
      for (var solution : r) {
        var fit = fits.get(solution.getConformerIndex());
        assertEquals(score(ref, fit, solution), solution.getSimilarity(), 5.1e-5);
      }
      boolean both = PIN || n == 2;
      assertEquals(both ? 2 : 1, r.size());
      assertEquals(both ? 1 : 0, r.get(0).getConformerIndex());
      if (both) {
        assertTrue(r.get(0).getSimilarity() > .99999);
        assertTrue(r.get(0).compareTo(r.get(1)) > 0);
      }
      var stretched = r.get(r.size() - 1);
      assertEquals(0, stretched.getConformerIndex());
      assertTrue(stretched.getSimilarity() > .97 && stretched.getSimilarity() < .98);
    }
  }
}
