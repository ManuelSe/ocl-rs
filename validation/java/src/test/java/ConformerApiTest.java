import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.lang.reflect.InvocationTargetException;
import java.net.URL;
import java.net.URLClassLoader;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class ConformerApiTest {
  private static StereoMolecule molecule(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
    return m;
  }

  @Test
  void metadataAndDeletion() {
    var m = molecule("CCCCC");
    m.setName("pentane");
    var c = new Conformer(m);
    assertEquals("pentane", c.getName());
    assertTrue(Double.isNaN(c.getEnergy()));
    assertEquals(0, c.getLikelihood());
    for (int i = 0; i < 5; i++) c.setX(i, 10 + i);
    c.setEnergy(-3.25);
    c.setLikelihood(.75);
    c.setName("selected");
    assertEquals(-1, c.getBondTorsion(1));
    for (int i = Short.MIN_VALUE; i <= Short.MAX_VALUE; i++) {
      c.setBondTorsion(1, (short)i);
      assertEquals(Math.floorMod(i, 360), c.getBondTorsion(1));
    }
    assertEquals(-1, c.getBondTorsion(2));
    var target = new StereoMolecule(m);
    var copy = new Conformer(c, target);
    assertSame(target, copy.getMolecule());
    assertEquals("selected (copy)", new Conformer(copy).getName());
    assertTrue(Double.isNaN(copy.getEnergy()));
    assertEquals(0, copy.getLikelihood());
    assertEquals(-3.25, c.getEnergy());
    assertEquals(.75, c.getLikelihood());
    copy.setBondTorsion(1, (short)90);
    assertEquals(Short.MAX_VALUE % 360, c.getBondTorsion(1));
    copy.copyTo(target);
    copy.setX(0, -1);
    assertEquals(10, target.getAtomX(0));
    assertEquals(10, c.getX(0));
    assertEquals(0, c.deleteAtoms(new boolean[5]));
    assertEquals(Short.MAX_VALUE % 360, c.getBondTorsion(1));
    boolean[] remove = {true, false, false, false, true};
    assertEquals(2, c.deleteAtoms(remove));
    m.deleteAtoms(remove);
    assertEquals(3, c.getSize());
    assertEquals(c.getSize(), m.getAllAtoms());
    assertEquals(-1, c.getBondTorsion(1));
    for (int i = 0; i < 3; i++) assertEquals(11 + i, c.getX(i));
  }

  @Test
  void rotorTopologyAndWeights() {
    for (int n = 4; n <= 18; n++) {
      var m = molecule("C".repeat(n));
      int[] bonds = IntStream.range(1, n-2).toArray();
      var mask = new boolean[n-1];
      assertEquals(n-3, TorsionDB.findRotatableBonds(m, true, mask));
      var flags = new boolean[n-1];
      assertArrayEquals(bonds, TorsionDescriptorHelper.findRotatableBonds(m, flags));
      assertArrayEquals(mask, flags);
      var weighted = new TorsionDescriptorHelper(m, true);
      assertArrayEquals(bonds, weighted.getRotatableBonds());
      var all = TorsionRelevanceHelper.getRelevance(m, (boolean[])null);
      var selected = TorsionRelevanceHelper.getRelevance(m, mask);
      var expected = new float[bonds.length];
      for (int b = 0; b < n-1; b++) {
        boolean internal = b != 0 && b != n-2;
        float weight = (internal ? 2f * Math.min(b+1, n-b-1) : 1f) / n;
        assertEquals(weight, all[b]);
        assertEquals(internal ? weight : 0, selected[b]);
        if (internal) expected[b-1] = weight;
      }
      assertArrayEquals(expected, weighted.getBondRelevances());
      assertArrayEquals(expected, TorsionRelevanceHelper.getRelevance(m, bonds));
      assertArrayEquals(expected, TorsionDescriptor.getRotatableBondWeights(m, bonds));
    }
    for (int n = 3; n <= 10; n++) {
      var ring = molecule("C1" + "C".repeat(n-1) + "1");
      assertEquals(0, TorsionDB.findRotatableBonds(ring, true, null));
      assertEquals(n < 6 ? 0 : n, TorsionDB.findRotatableBonds(ring, false, null));
      assertEquals(n == 3 ? 0 : n, TorsionDescriptorHelper.findRotatableBonds(ring, null).length);
      for (float w : TorsionRelevanceHelper.getRelevance(ring, (boolean[])null)) assertEquals(.33f, w);
    }
  }

  @Test
  void extendedAxes() {
    for (int triples = 0; triples <= 3; triples++) {
      var m = molecule("CC" + "C#C".repeat(triples) + "CC");
      int n = m.getAtoms();
      var flag = new boolean[n-1];
      assertEquals(1, TorsionDB.findRotatableBonds(m, true, flag));
      int b = IntStream.range(0,n-1).filter(i -> flag[i]).findFirst().orElseThrow();
      var detail = new TorsionDetail();
      assertFalse(detail.classify(m, 0));
      assertFalse(detail.isValid());
      var a = new int[4];
      String id = TorsionDB.getTorsionID(m, b, a, detail);
      assertNotNull(id);
      assertTrue(detail.isValid());
      assertEquals(id, detail.getID());
      assertEquals(2*triples, detail.getAlkyneAtomCount());
      assertEquals(n, detail.getFragment().getAllAtoms());
      int[] path = IntStream.range(0,n).map(i -> a[0] == 0 ? i : n-1-i).toArray();
      assertArrayEquals(new int[]{path[0],path[1],path[n-2],path[n-1]}, a);
      assertArrayEquals(path, TorsionDB.getExtendedAtomSequence(m, a));
      int[] rear = {path[2], path[n-3]};
      assertArrayEquals(rear, TorsionDB.findRearAtoms(m, a));
      for (int i = 0; i < 2; i++) {
        assertEquals(a[3*i], detail.getReferenceAtom(i));
        assertEquals(a[i+1], detail.getCentralAtom(i));
        assertEquals(rear[i], detail.getRearAtom(i));
      }
    }
  }

  private static void orient(StereoMolecule m, int deg) {
    double t = Math.toRadians(deg);
    m.getAtomCoordinates(0).set(0, 1, 0);
    m.getAtomCoordinates(1).set(0, 0, 0);
    m.getAtomCoordinates(2).set(1, 0, 0);
    m.getAtomCoordinates(3).set(1, Math.cos(t), -Math.sin(t));
  }

  @Test
  void circularDistance() {
    var m = molecule("CCCC");
    int[] a = {0,1,2,3};
    var helper = new TorsionDescriptorHelper(m, new int[]{1}, false);
    assertNull(helper.getBondRelevances());
    orient(m, 0);
    var zero = new Conformer(m);
    zero.calculateDescriptor(helper);
    assertEquals("Torsions: 0(360)", zero.getTorsionDescriptor().toString());
    for (int d = -179; d <= 179; d++) {
      orient(m, d);
      var c = new Conformer(m);
      c.calculateDescriptor(helper);
      assertEquals(Math.toRadians(d), TorsionDB.calculateTorsionExtended(m, a), 1e-14);
      assertEquals(Math.toRadians(d), TorsionDB.calculateTorsionExtended(c, a), 1e-14);
      assertTrue(helper.getTorsionDescriptor().equals(helper.getTorsionDescriptor(c)));
      var exact = new TorsionDescriptor(new float[]{(float)Math.toRadians(Math.floorMod(d,360))},
          new float[]{(float)(2*Math.PI)}, null);
      assertTrue(c.getTorsionDescriptor().equals(exact));
      assertEquals(Math.abs(d) / 180., exact.getDissimilarity(zero.getTorsionDescriptor()), 2e-7);
      assertEquals(1 - Math.abs(d) / 180., zero.getSimilarity(c), 2e-7);
      assertEquals(zero.getSimilarity(c), c.getSimilarity(zero));
      if (Math.abs(d) != 15) assertEquals(Math.abs(d) < 15, zero.equals(c));
    }
  }

  @Test
  void symmetryOrbits() {
    String[] suffix = {">","<","+","-","","="};
    for (int i = 0; i < suffix.length; i++) {
      String id = "x" + suffix[i];
      assertEquals(new int[]{0,0,1,1,2,3}[i], TorsionDB.getSymmetryType(id));
      assertEquals(i==1 || i==3, TorsionDB.isInverted(id));
      assertEquals("x" + suffix[i<4 ? i & ~1 : i], TorsionDB.normalizeID(id));
      for (int d = -180; d <= 180; d++) {
        int angle = Math.floorMod(i==1 || i==3 ? -d : d, i==2 || i==3 || i==5 ? 180 : 360);
        int index = i==4 ? Math.abs(d) : i==5 ? Math.min(angle, 180-angle) : angle;
        assertEquals(index, TorsionDB.getNormalizedTorsionIndex(id, Math.toRadians(d)));
      }
    }
  }

  private static final String PEAKS = "gGQHH@aJnZBACiAs_XIw^`>";
  private static final String INVERSE = "gJQHBIAIfjdPztTyoLD<";
  private static final String HALF = "gGQHAJAIfj@CiQs_XIw]`-";
  private static final int ANGLES = TorsionDB.MODE_ANGLES, BINS = TorsionDB.MODE_BINS;

  @Test
  void mergedPeaks() {
    TorsionDB.initialize(ANGLES);
    assertArrayEquals(new short[]{5}, TorsionDB.getTorsions(PEAKS));
    assertArrayEquals(new short[]{100}, TorsionDB.getTorsionFrequencies(PEAKS));
    assertArrayEquals(new short[]{-11,23}, TorsionDB.getTorsionRanges(PEAKS)[0]);
    for (int degree = 0; degree <= 30; degree++)
      assertEquals(degree <= 23 ? TorsionDB.TORSION_GREEN :
          degree <= 28 ? TorsionDB.TORSION_YELLOW : TorsionDB.TORSION_RED,
          TorsionDB.getTorsionStrainClass(PEAKS, Math.toRadians(degree)));
    assertNull(TorsionDB.getTorsions(null));
    assertEquals(TorsionDB.TORSION_NOT_FOUND, TorsionDB.getTorsionStrainClass("unknown", 0));
  }

  // Each initialization sequence gets its own copy of the singleton and bundled tables.
  private static class Tables extends URLClassLoader {
    final Class<?> db;
    Tables() throws Exception {
      super(new URL[]{origin(TorsionDB.class), origin(Molecule.class)}, ClassLoader.getPlatformClassLoader());
      db = loadClass(TorsionDB.class.getName());
    }
    static URL origin(Class<?> cls) { return cls.getProtectionDomain().getCodeSource().getLocation(); }
    void load(int mode, int span) throws Exception {
      db.getMethod("initialize", int.class, int.class).invoke(null, mode, span);
    }
    short[] angles(String id) throws Exception {
      return (short[]) db.getMethod("getTorsions", String.class).invoke(null, id);
    }
    byte[] bins(String id) throws Exception {
      return (byte[]) db.getMethod("getTorsionBinCounts", String.class).invoke(null, id);
    }
  }

  @Test
  void combinedModes() throws Exception {
    assertEquals(PEAKS, TorsionDB.normalizeID(PEAKS));
    try (var db = new Tables()) {
      db.load(ANGLES | BINS, 15);
      assertArrayEquals(new short[]{4,6}, db.angles(PEAKS));
      assertEquals(72, db.bins(PEAKS).length);
    }
  }

  @Test
  void stagedControl() throws Exception {
    assertTrue(TorsionDB.isInverted(INVERSE));
    try (var db = new Tables()) {
      db.load(ANGLES | BINS, 0);
      assertArrayEquals(new short[]{4,6}, db.angles(PEAKS));
    }
    for (int first : new int[]{ANGLES,BINS})
      try (var db = new Tables()) {
        db.load(first, 15);
        db.load(ANGLES | BINS, 15);
        assertArrayEquals(new short[]{5}, db.angles(PEAKS));
        assertArrayEquals(new short[]{71}, db.angles(INVERSE));
        assertEquals(72, db.bins(INVERSE).length);
      }
  }

  @Test
  void stagedInversion() throws Exception {
    assertEquals("gJQHBIAIfjdPztTyoLD>", TorsionDB.normalizeID(INVERSE));
    try (var db = new Tables()) {
      db.load(ANGLES, 15);
      assertArrayEquals(new short[]{71}, db.angles(INVERSE));
      db.load(BINS, 15);
      var ex = assertThrows(InvocationTargetException.class, () -> db.bins(INVERSE));
      assertInstanceOf(NullPointerException.class, ex.getCause());
      assertEquals("get72BinCounts", ex.getCause().getStackTrace()[0].getMethodName());
    }
    try (var db = new Tables()) {
      db.load(BINS, 15);
      assertEquals(72, db.bins(INVERSE).length);
      var ex = assertThrows(InvocationTargetException.class, () -> db.load(ANGLES, 15));
      assertInstanceOf(NullPointerException.class, ex.getCause());
      assertEquals("mergeTorsions", ex.getCause().getStackTrace()[0].getMethodName());
    }
  }

  @Test
  void inverseControl() {
    TorsionDB.initialize(ANGLES);
    TorsionDB.initialize(BINS);
    assertEquals(72, TorsionDB.getTorsionBinCounts(INVERSE).length);
    TorsionDB.initialize(ANGLES, 15);
    assertArrayEquals(new short[]{289}, TorsionDB.getTorsions(TorsionDB.normalizeID(INVERSE)));
    assertArrayEquals(new short[]{71}, TorsionDB.getTorsions(INVERSE));
    assertArrayEquals(new short[]{53,83}, TorsionDB.getTorsionRanges(INVERSE)[0]);
  }

  @Test
  void inversePeriod() {
    TorsionDB.initialize(ANGLES);
    TorsionDB.initialize(BINS);
    assertEquals(TorsionDetail.SYMMETRY_C1D2, TorsionDB.getSymmetryType(HALF));
    assertArrayEquals(new short[]{6,114,160,186,294,340},
        TorsionDB.getTorsions(TorsionDB.normalizeID(HALF)));
    assertArrayEquals(new short[]{200,246,354,380,426,534}, TorsionDB.getTorsions(HALF));
    assertArrayEquals(new short[]{360}, TorsionDB.getTorsions("gJQAAIRYjPNcENbwVB^`<"));
  }
}
