import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.SimilarityMode;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.shape.ShapeDocking;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import org.junit.jupiter.api.Test;

class ShapeDockingTest {
  private static Coordinates[] target() {
    return new Coordinates[] {
      new Coordinates(-.75, 0, 0),
      new Coordinates(.75, 0, 0),
      new Coordinates(-1.26, 1.42, 0),
      new Coordinates(1.26, -.71, 1.23)
    };
  }

  private static ShapeDocking engine(boolean move) {
    ShapeVolume v = new ShapeVolume();
    int i = 0;
    for (Coordinates p : target()) v.addAtomVolume(new AtomicGaussian(i++, 6, p));
    // A marker absent in butane gives a no-match control at full pharmacophore weight.
    v.addPharmacophorePoint(
        new PPGaussian(
            6,
            new SimplePharmacophorePoint(
                0, new Coordinates(), IPharmacophorePoint.Functionality.DONOR)));
    var seq = new TransformationSequence();
    if (move) {
      seq.addTransformation(new Rotation(new double[][] {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}}));
      seq.addTransformation(new Translation(11, -8, 3));
    }
    var d = new ShapeDocking(v, seq);
    var setting = d.getPhesaSetting();
    assertSame(setting, d.getPhesaSetting());
    assertEquals(SimilarityMode.TVERSKY, setting.getSimMode());
    assertEquals(.5, setting.getPpWeight());
    assertFalse(setting.isUseDirectionality());
    assertTrue(setting.isUseTriangle());
    assertEquals(20, setting.getNrOptimizationsPMI());
    assertEquals(100, setting.getNrOptimizationsTriangle());
    setting.setPpWeight(0);
    setting.setUseTriangle(false);
    return d;
  }

  private static StereoMolecule input(String smiles) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(147);
    return parser.parseMolecule(smiles);
  }

  // Equal carbon radii make all Gaussian prefactors cancel in the Tversky ratio.
  private static double overlap(Coordinates[] a, Coordinates[] b) {
    double sum = 0;
    for (var p : a)
      for (var q : b) {
        double d = p.distanceSquared(q);
        double radius = 1.77f;
        if (d < 3.2 * 3.2) sum += Math.exp(-2.41798793102 * d / (2 * radius * radius));
      }
    return sum;
  }

  private static int rotamer(Conformer pose) {
    StereoMolecule m = pose.getMolecule();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(4, m.getAtoms());
    assertEquals(14, m.getAllAtoms());
    assertEquals(13, m.getAllBonds());
    int left = -1, right = -1;
    for (int i = 0; i < 14; i++) {
      assertEquals(i < 4 ? 6 : 1, m.getAtomicNo(i));
      assertEquals(i < 4 ? 4 : 1, m.getAllConnAtoms(i));
      if (i < 4 && m.getConnAtoms(i) == 1) {
        if (left < 0) left = i;
        else right = i;
      }
      for (int j = 0; j < m.getAllConnAtoms(i); j++) {
        int k = m.getConnAtom(i, j);
        assertEquals(1, m.getConnBondOrder(i, j));
        double d = pose.getCoordinates(i).distance(pose.getCoordinates(k));
        assertEquals(i < 4 && k < 4 ? 1.53 : 1.09, d, .1);
      }
    }
    assertTrue(left >= 0 && right >= 0);
    Coordinates a = pose.getCoordinates(left),
        b = pose.getCoordinates(m.getConnAtom(left, 0)),
        c = pose.getCoordinates(m.getConnAtom(right, 0)),
        d = pose.getCoordinates(right);
    // Compare the normals of the two planes that share the inner bond.
    Coordinates axis = c.subC(b).unitC(), u = axis.cross(a.subC(b)), v = axis.cross(d.subC(c));
    double phi = Math.toDegrees(Math.atan2(axis.dot(u.cross(v)), u.dot(v)));
    if (Math.abs(phi) > 150) {
      assertEquals(180, Math.abs(phi), 5);
      assertTrue(a.distance(d) > 3.7);
      return 1;
    }
    assertEquals(60, Math.abs(phi), 15);
    assertTrue(a.distance(d) < 3.4);
    return phi > 0 ? 2 : 4;
  }

  private static void frame(Conformer c, Conformer transformed) {
    assertEquals(c.getSize(), transformed.getSize());
    for (int i = 0; i < c.getSize(); i++) {
      assertEquals(c.getMolecule().getAtomicNo(i), transformed.getMolecule().getAtomicNo(i));
      assertEquals(11 - c.getY(i), transformed.getX(i), 1e-8);
      assertEquals(-8 + c.getX(i), transformed.getY(i), 1e-8);
      assertEquals(3 + c.getZ(i), transformed.getZ(i), 1e-8);
    }
  }

  @Test
  void rankedRotamers() {
    StereoMolecule m = input("CCCC");
    String id = m.getIDCode();
    Coordinates[] points = new Conformer(m).getCoordinates();
    var poses = engine(false).dock(m, null);
    assertEquals(4, m.getAllAtoms());
    assertEquals(id, m.getIDCode());
    for (int i = 0; i < 4; i++) assertEquals(0, points[i].distance(m.getAtomCoordinates(i)));
    var moved = engine(true).dock(input("CCCC"), () -> false);
    assertEquals(3, poses.size());
    assertEquals(poses.size(), moved.size());
    int found = 0;
    double previous = Double.POSITIVE_INFINITY;
    Coordinates[] ref = target();
    for (int i = 0; i < poses.size(); i++) {
      var c = poses.get(i);
      found |= rotamer(c);
      frame(c, moved.get(i));
      Coordinates[] fit = java.util.Arrays.copyOf(c.getCoordinates(), 4);
      double score = overlap(fit, ref) / (.95 * overlap(fit, fit) + .05 * overlap(ref, ref));
      assertTrue(score > .9 && score < 1);
      assertTrue(score < previous - 1e-4);
      previous = score;
    }
    assertEquals(7, found);
  }

  private static double handed(Conformer c) {
    StereoMolecule m = c.getMolecule();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(4, m.getAtoms());
    assertEquals(8, c.getSize());
    Coordinates center = null, f = null, cl = null, me = null;
    for (int i = 0; i < m.getAtoms(); i++) {
      int z = m.getAtomicNo(i);
      if (z == 9) f = c.getCoordinates(i);
      else if (z == 17) cl = c.getCoordinates(i);
      else if (m.getConnAtoms(i) == 1) me = c.getCoordinates(i);
      else center = c.getCoordinates(i);
    }
    return cl.subC(center).dot(f.subC(center).cross(me.subC(center)));
  }

  @Test
  void handedness() {
    for (String tag : new String[] {"@", "@@"}) {
      String s = "C[C" + tag + "H](F)Cl";
      var poses = engine(false).dock(input(s), null);
      var moved = engine(true).dock(input(s), null);
      assertEquals(1, poses.size());
      assertEquals(1, moved.size());
      frame(poses.get(0), moved.get(0));
      double triple = handed(poses.get(0));
      assertTrue((tag.equals("@") ? -1 : 1) * triple > 2);
      assertEquals(triple, handed(moved.get(0)), 1e-8);
    }
  }

  @Test
  void cancellationAndMarker() {
    var engine = engine(false);
    int[] calls = {0};
    assertTrue(
        engine
            .dock(
                input("CCCC"),
                () -> {
                  calls[0]++;
                  return true;
                })
            .isEmpty());
    assertTrue(calls[0] > 0);
    assertEquals(3, engine.dock(input("CCCC"), null).size());
    engine.getPhesaSetting().setPpWeight(1);
    assertTrue(engine.dock(input("CCCC"), null).isEmpty());
  }

  @Test
  void generatedDistances() {
    // Match by signed rotamer before testing the whole distance matrix, including H.
    StereoMolecule canonical = new Canonizer(input("CCCC")).getCanMolecule(true);
    var raw = new ConformerSetGenerator(false).generateConformerSet(canonical);
    var poses = engine(true).dock(input("CCCC"), null);
    assertEquals(3, raw.size());
    assertEquals(raw.size(), poses.size());
    var generated = new java.util.HashMap<Integer, Conformer>();
    for (var c : raw) assertNull(generated.put(rotamer(c), c));
    for (var pose : poses) {
      var free = generated.remove(rotamer(pose));
      assertNotNull(free);
      for (int i = 0; i < 14; i++)
        for (int j = 0; j < i; j++)
          assertEquals(
              free.getCoordinates(i).distance(free.getCoordinates(j)),
              pose.getCoordinates(i).distance(pose.getCoordinates(j)),
              1e-8);
    }
    assertTrue(generated.isEmpty());
  }
}
