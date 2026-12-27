import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;
import org.openmolecules.chem.conf.gen.*;

@Isolated // The fragment constructor consults the shared TorsionDB.
class BondRotationTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-12;

  private static StereoMolecule read(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    var m = Objects.requireNonNull(parser.parseMolecule(s));
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static void point(Coordinates p, double x, double y, double z) {
    assertEquals(x, p.x, EPS);
    assertEquals(y, p.y, EPS);
    assertEquals(z, p.z, EPS);
  }

  private static StereoMolecule strand(String s, double radius) {
    var m = read(s);
    double[][] xyz = {{-1, radius, 0}, {0, 0, 0}, {1.5, 0, 0}, {2.5, 1, 0}, {4, 1, 0}};
    for (int i = 0; i < m.getAllAtoms(); i++)
      m.getAtomCoordinates(i).set(xyz[i][0], xyz[i][1], xyz[i][2]);
    m.invalidateHelperArrays(cHelperBitsStereo);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void kinematics() {
    for (double radius : new double[] {1.1, 1e-9})
      for (double angle :
          new double[] {
            0, Math.PI / 2, -Math.PI / 3, Math.PI - 1e-8, -Math.PI + 1e-8, 2 * Math.PI
          }) {
        var m = strand("CCCC", radius);
        var h = new BondRotationHelper(m);
        assertArrayEquals(new int[] {1}, h.getRotatableBonds());
        var torsion = h.getTorsionAtoms()[0];
        assertArrayEquals(new int[] {0, 1, 2, 3}, torsion);
        double cos = Math.cos(angle), sin = Math.sin(angle);
        for (boolean big : new boolean[] {false, true}) {
          var conf = new Conformer(m);
          h.rotateAroundBond(0, angle, conf, big);
          point(conf.getCoordinates(0), -1, big ? radius : radius * cos, big ? 0 : radius * sin);
          point(conf.getCoordinates(1), 0, 0, 0);
          point(conf.getCoordinates(2), 1.5, 0, 0);
          point(conf.getCoordinates(3), 2.5, big ? cos : 1, big ? -sin : 0);
          assertEquals(
              0, Math.IEEEremainder(conf.calculateTorsion(torsion) - angle, 2 * Math.PI), EPS);
          for (int i = 0; i < 3; i++) {
            double before = m.getAtomCoordinates(i).distance(m.getAtomCoordinates(i + 1));
            assertEquals(before, conf.getCoordinates(i).distance(conf.getCoordinates(i + 1)), EPS);
          }
          h.rotateAroundBond(0, -angle, conf, big);
          point(conf.getCoordinates(0), -1, radius, 0);
          point(conf.getCoordinates(3), 2.5, 1, 0);
          point(m.getAtomCoordinates(0), -1, radius, 0);
          point(m.getAtomCoordinates(3), 2.5, 1, 0);
        }
        h.rotateSmallerSide(0, angle); // bond 0 is terminal
        point(m.getAtomCoordinates(0), -1, radius, 0);
        h.rotateSmallerSide(1, angle);
        point(m.getAtomCoordinates(0), -1, radius * cos, radius * sin);
        point(m.getAtomCoordinates(3), 2.5, 1, 0);
        h.rotateSmallerSide(1, -angle);
        point(m.getAtomCoordinates(0), -1, radius, 0);
      }
  }

  @Test
  void poseAndEncoding() {
    var m = read("CCCCC");
    double[][] p = {{0, 0, 1}, {1, 0, 0}, {2, 1, 0}, {3, 2, 1}, {4, 1, 1}};
    for (int i = 0; i < 5; i++) m.getAtomCoordinates(i).set(p[i][0], p[i][1], p[i][2]);
    m.invalidateHelperArrays(cHelperBitsStereo);
    var h = new BondRotationHelper(m);
    String first = m.getIDCoordinates();
    String id = m.getIDCode();
    var conf = new Conformer(m);
    h.rotateAroundBond(1, Math.PI / 2, conf, false);
    h.rotateSmallerSide(2, Math.PI / 2);
    // Direction (1,1,1) through (3,2,1), right-hand rotation by -90 degrees.
    double a = 1 / Math.sqrt(3);
    point(m.getAtomCoordinates(4), 3 - a, 2 - a, 1 + 2 * a);
    point(conf.getCoordinates(4), 3 - a, 2 - a, 1 + 2 * a);
    for (int i = 0; i < 4; i++) point(m.getAtomCoordinates(i), p[i][0], p[i][1], p[i][2]);
    m.getCanonizer().invalidateCoordinates();
    assertEquals(id, m.getIDCode());
    assertNotEquals(first, m.getIDCoordinates());
    assertEquals(new Canonizer(m).getEncodedCoordinates(), m.getIDCoordinates());
  }

  @Test
  void spectators() {
    for (String s : List.of("CCCC.O", "CCCC.[Na+]")) {
      var m = strand(s, 1);
      var h = new BondRotationHelper(m);
      for (boolean big : new boolean[] {false, true}) {
        var conf = new Conformer(m);
        h.rotateAroundBond(0, Math.PI / 2, conf, big);
        assertEquals(Math.PI / 2, conf.calculateTorsion(h.getTorsionAtoms()[0]), EPS);
        boolean moved = PIN && big;
        point(conf.getCoordinates(4), 4, moved ? 0 : 1, moved ? -1 : 0);
        point(m.getAtomCoordinates(4), 4, 1, 0);
      }
    }
  }

  @Test
  void state() {
    var m = read("CCCCC");
    var h = new BondRotationHelper(m);
    assertArrayEquals(new int[] {1, 2}, h.getRotatableBonds());
    assertArrayEquals(new int[] {1, 3}, h.getRotationCenters());
    assertArrayEquals(new int[] {0, 1}, h.getSmallerSideAtomLists()[0]);
    assertArrayEquals(new int[] {3, 4}, h.getSmallerSideAtomLists()[1]);
    assertArrayEquals(new int[] {2, 1}, h.getRearAtoms()[0]);
    assertArrayEquals(new int[] {3, 2}, h.getRearAtoms()[1]);
    assertNotNull(h.getTorsionIDs()[0]);
    assertEquals(h.getTorsionIDs()[0], h.getTorsionIDs()[1]);
    var bonds = h.getRotatableBonds().clone();
    var centers = h.getRotationCenters().clone();
    var sides = h.getSmallerSideAtomLists().clone();
    var torsions = h.getTorsionAtoms().clone();
    var rear = h.getRearAtoms().clone();
    var ids = h.getTorsionIDs().clone();
    h.setRotatableBonds(bonds);
    h.setRotationCenters(centers);
    h.setSmallerSideAtomLists(sides);
    h.setTorsionAtoms(torsions);
    h.setRearAtoms(rear);
    h.setTorsionIDs(ids);
    assertSame(bonds, h.getRotatableBonds());
    assertSame(centers, h.getRotationCenters());
    assertSame(sides, h.getSmallerSideAtomLists());
    assertSame(torsions, h.getTorsionAtoms());
    assertSame(rear, h.getRearAtoms());
    assertSame(ids, h.getTorsionIDs());
    m.addBond(0, 4, cBondTypeSingle);
    m.ensureHelperArrays(cHelperCIP);
    h.initialize();
    assertEquals(0, h.getRotatableBonds().length);
    for (int b = 0; b < 5; b++) assertFalse(h.isRotatableBond(b));
    for (String s : List.of("CC", "CCC", "C1CCCCCCC1", "CC=CC", "CC#CC", "c1ccccc1")) {
      assertEquals(0, new BondRotationHelper(read(s)).getRotatableBonds().length);
    }
  }

  private static StereoMolecule explicit(String s) {
    var m = read(s);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(cHelperSymmetrySimple);
    return m;
  }

  @Test
  void terminalHydrogens() {
    for (String s : List.of("CCO", "CCN", "CO", "OO", "CC(=O)O", "CC(=O)N")) {
      var m = explicit(s);
      assertEquals(0, new BondRotationHelper(m).getRotatableBonds().length);
      var h = new BondRotationHelper(m, true);
      assertEquals(1, h.getRotatableBonds().length);
      int[] atoms = h.getTorsionAtoms()[0];
      assertEquals(1, m.getAtomicNo(atoms[3]));
      var c = new Conformer(m);
      double before = c.calculateTorsion(atoms);
      h.rotateAroundBond(0, .8, c, false);
      assertEquals(
          0, Math.IEEEremainder(c.calculateTorsion(atoms) - before - .8, 2 * Math.PI), EPS);
      int hydrogen = atoms[3], anchor = atoms[2];
      assertEquals(
          m.getAtomCoordinates(anchor).distance(m.getAtomCoordinates(hydrogen)),
          c.getCoordinates(anchor).distance(c.getCoordinates(hydrogen)),
          EPS);
      assertEquals(0, m.getAtomZ(hydrogen), EPS);
    }
  }

  @Test
  void terminalSelection() {
    for (String s :
        List.of(
            "CCO",
            "CCN",
            "CO",
            "CC=N",
            "N=N",
            "CC(=O)N",
            "OCCO",
            "CCO[2H]",
            "CCO[3H]",
            "CCN([2H])[2H]")) {
      for (int level : new int[] {cHelperRings, cHelperCIP, cHelperSymmetrySimple}) {
        var m = read(s);
        m.invalidateHelperArrays(cHelperAll);
        m.ensureHelperArrays(level);
        if (PIN)
          assertThrows(ArrayIndexOutOfBoundsException.class, () -> new BondRotationHelper(m, true));
        else {
          var h = new BondRotationHelper(m, true);
          boolean labeled = s.contains("[");
          assertArrayEquals(
              labeled || s.equals("OCCO") ? new int[] {1} : new int[0], h.getRotatableBonds());
          if (labeled) assertEquals(1, m.getAtomicNo(h.getTorsionAtoms()[0][3]));
        }
      }
    }
    for (String s : List.of("CC=N", "N=N")) {
      var m = explicit(s);
      var h = new BondRotationHelper(m, true);
      assertEquals(PIN ? 1 : 0, h.getRotatableBonds().length);
    }
  }

  private static RotatableBond rotor(StereoMolecule m, int b, boolean steps) {
    TorsionDB.initialize(TorsionDB.MODE_ANGLES);
    m.ensureHelperArrays(cHelperSymmetrySimple);
    var skip = new boolean[m.getAllBonds()];
    skip[b] = true;
    var f = new int[m.getAllAtoms()];
    var d = new int[f.length];
    assertEquals(2, m.getFragmentNumbers(f, skip, true));
    assertEquals(1, m.getFragmentNumbers(d, false, true));
    var p = new RigidFragmentProvider(42, null, false);
    RigidFragment[] fragments = {p.createFragment(m, f, 0), p.createFragment(m, f, 1)};
    var r =
        steps
            ? new RotatableBond(m, b, f, d, f.length, fragments, true)
            : new RotatableBond(m, b, f, d, f.length, fragments);
    assertEquals(b, r.getBond());
    for (int i = 0; i < 2; i++) {
      assertEquals(f[r.getTorsionAtoms()[i + 1]], r.getFragmentNo(i));
      assertSame(fragments[r.getFragmentNo(i)], r.getFragment(i));
    }
    assertEquals(f[m.getBondAtom(0, b)] == r.getFragmentNo(0), r.areBondAtomsInFragmentOrder());
    return r;
  }

  @Test
  void normalTorsions() {
    for (String s : List.of("CCCC", "CCCCC", "CCOCC", "CCC#CCC", "CCC#CC#CCC")) {
      var m = read(s);
      var h = new BondRotationHelper(m);
      for (boolean steps : new boolean[] {false, true}) {
        var r = rotor(m, h.getRotatableBonds()[0], steps);
        assertArrayEquals(h.getTorsionAtoms()[0], r.getTorsionAtoms());
        assertArrayEquals(h.getSmallerSideAtomLists()[0], r.getSmallerSideAtoms());
        assertEquals(h.getRotationCenters()[0], r.getRotationCenter());
        assertEquals(4f / m.getAtoms(), r.getRelevance());
        assertEquals(steps ? null : h.getTorsionIDs()[0], r.getTorsionID());
        assertEquals(r.getTorsionCount(), r.getDefaultFrequencies().length);
        assertEquals(r.getTorsionCount(), r.getDefaultTorsionRanges().length);
        if (steps)
          assertArrayEquals(new short[] {0, 60, 120, 180, 240, 300}, r.getDefaultTorsions());
        else assertTrue(r.getTorsionCount() > 0);
      }
    }
  }

  @Test
  void relevance() {
    for (String s : List.of("CCCC", "CCCCC", "CCOCC", "CCNCC", "CCC#CCC")) {
      var m = explicit(s);
      var h = new BondRotationHelper(m);
      var r = rotor(m, h.getRotatableBonds()[0], true);
      assertEquals(7, r.getSmallerSideAtoms().length);
      assertEquals((PIN ? 14f : 4f) / m.getAtoms(), r.getRelevance());
      assertArrayEquals(h.getSmallerSideAtomLists()[0], r.getSmallerSideAtoms());
    }
  }

  @Test
  void extendedReference() {
    for (String s :
        List.of("CCC#CCC", "CCC#CC#CCC", "CCC#CS(F)(F)(F)(F)F", "CCC#CC#CS(F)(F)(F)(F)F")) {
      var m = read(s);
      var h = new BondRotationHelper(m);
      int b = h.getRotatableBonds()[0];
      int[] a = new int[4], rear = new int[2];
      BondRotationHelper.predictAtomSequence(m, b, a, rear);
      int end = s.contains("#CC#") ? 6 : 4;
      assertArrayEquals(new int[] {2, end - 1}, rear);
      assertArrayEquals(new int[] {0, 1, end, PIN ? end - 1 : end + 1}, a);
      if (s.contains("S")) {
        assertNull(h.getTorsionIDs()[0]);
        assertArrayEquals(a, h.getTorsionAtoms()[0]);
        assertArrayEquals(a, rotor(m, b, true).getTorsionAtoms());
      } else assertArrayEquals(new int[] {0, 1, end, end + 1}, h.getTorsionAtoms()[0]);
    }
  }

  private static void prediction(String s, int[] a, short[] angles, short[] frequencies) {
    var m = read(s);
    for (int k = 0; k < 2; k++) {
      var p = new TorsionPrediction(m, a);
      assertArrayEquals(angles, p.getTorsions(), s);
      assertArrayEquals(frequencies, p.getTorsionFrequencies(), s);
      assertEquals(angles.length, p.getTorsionRanges().length);
      for (int i = 0; i < angles.length; i++) {
        int x = angles[i];
        int half = x == 0 && PIN && s.contains("S") ? 0 : 15;
        assertArrayEquals(
            new short[] {(short) (x - half), (short) (x + half)}, p.getTorsionRanges()[i]);
      }
      a = new int[] {a[3], a[2], a[1], a[0]};
    }
  }

  @Test
  void predictions() {
    prediction(
        "CCCC", new int[] {0, 1, 2, 3}, new short[] {60, 180, 300}, new short[] {25, 50, 25});
    prediction(
        "CCC(C)C", new int[] {0, 1, 2, -1}, new short[] {60, 180, 300}, new short[] {40, 20, 40});
    prediction(
        "CCC(C)(C)C", new int[] {0, 1, 2, 3}, new short[] {60, 180, 300}, new short[] {33, 33, 33});
    prediction("C=CCC", new int[] {0, 1, 2, 3}, new short[] {120, 240}, new short[] {50, 50});
    prediction("C=C(C)CC", new int[] {0, 1, 3, 4}, new short[] {90, 270}, new short[] {50, 50});
    prediction(
        "C=CC(C)C", new int[] {0, 1, 2, -1}, new short[] {0, 120, 240}, new short[] {60, 20, 20});
    prediction(
        "C=CC(C)F", new int[] {0, 1, 2, 3}, new short[] {0, 120, 240}, new short[] {20, 40, 40});
    prediction("C=C(C)C(C)C", new int[] {0, 1, 3, -1}, new short[] {0, 180}, new short[] {50, 50});
    prediction("C=C(C)C(C)F", new int[] {0, 1, 3, 4}, new short[] {90, 270}, new short[] {50, 50});
    prediction(
        "C=CC(C)(C)C",
        new int[] {0, 1, 2, 3},
        new short[] {0, 60, 120, 180, 240, 300},
        new short[] {16, 16, 16, 16, 16, 16});
    prediction("C=CC=C", new int[] {0, 1, 2, 3}, new short[] {0, 180}, new short[] {10, 90});
    prediction(
        "C=C(C)C=C",
        new int[] {0, 1, 3, 4},
        new short[] {0, 50, 130, 180, 230, 310},
        new short[] {40, 5, 5, 40, 5, 5});
    prediction("CC#CCC", new int[] {1, 2, 3, 4}, new short[] {180}, new short[] {100});
  }

  @Test
  void octahedral() {
    String s = "CCS(F)(F)(F)(F)F";
    short[] angles = PIN ? new short[] {45, 135, 315, 0} : new short[] {45, 135, 225, 315};
    prediction(s, new int[] {0, 1, 2, 3}, angles, new short[] {25, 25, 25, 25});
    assertArrayEquals(angles, rotor(read(s), 1, false).getDefaultTorsions());
  }
}
