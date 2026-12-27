import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;

class FragmentGeometryTest {
  // conformergen-005
  private static final boolean PIN = true;

  private static ConformerGenerator generator(String s, RigidFragmentCache cache) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var g = new ConformerGenerator(123, cache, false);
    assertTrue(g.initializeConformers(m, 1, 40, false));
    return g;
  }

  private static BaseConformer base(ConformerGenerator g) {
    return g.getBaseConformer(new int[g.getRigidFragments().length]);
  }

  // Project both terminal rays onto the plane normal to the bond axis.
  private static Coordinates ray(Conformer c, int center, int rear, int end, Coordinates axis) {
    if (end >= 0) {
      Coordinates v = c.getCoordinates(end).subC(c.getCoordinates(center));
      return v.sub(axis.scaleC(axis.dot(v))).unit();
    }
    // A virtual terminal lies opposite the two symmetry-equivalent radial directions.
    var m = c.getMolecule();
    var v = new Coordinates();
    int count = 0;
    for (int i = 0; i < m.getConnAtoms(center); i++) {
      int a = m.getConnAtom(center, i);
      if (a != rear && m.getAtomicNo(a) > 1) {
        v.sub(ray(c, center, rear, a, axis));
        count++;
      }
    }
    assertEquals(2, count);
    return v.unit();
  }

  private static double angle(Conformer c, int[] t) {
    c.getMolecule().ensureHelperArrays(Molecule.cHelperNeighbours);
    Coordinates axis = c.getCoordinates(t[2]).subC(c.getCoordinates(t[1])).unit();
    Coordinates a = ray(c, t[1], t[2], t[0], axis);
    Coordinates b = ray(c, t[2], t[1], t[3], axis);
    return Math.toDegrees(Math.atan2(axis.dot(b.cross(a)), a.dot(b)));
  }

  private static void check(Conformer c, RotatableBond rb, double expected) {
    assertEquals(0, Math.IEEEremainder(angle(c, rb.getTorsionAtoms()) - expected, 360), 1e-8);
  }

  private static void verifySides(Conformer before, Conformer after, RotatableBond r) {
    boolean[] moves = new boolean[before.getSize()];
    for (int i : r.getSmallerSideAtoms()) moves[i] = true;
    for (int i = 0; i < before.getSize(); i++) {
      if (!moves[i] || i == r.getRotationCenter())
        assertEquals(0, before.getCoordinates(i).distance(after.getCoordinates(i)));
      for (int j = 0; j < i; j++)
        if (moves[i] == moves[j]) {
          assertEquals(
              before.getCoordinates(i).distance(before.getCoordinates(j)),
              after.getCoordinates(i).distance(after.getCoordinates(j)),
              1e-10);
        }
    }
  }

  @Test
  void unrecordedTorsions() {
    var cache = RigidFragmentCache.createInstance(null);
    for (String s : List.of("CCCC", "CCCCC", "CC(C)CC", "CC(C)C(C)C", "CCC#CCC", "CCCCC.CC")) {
      var b = base(generator(s, cache));
      for (int i = 0; i < b.getRotatableBonds().length; i++) {
        var r = b.getRotatableBonds()[i];
        var atoms = r.getTorsionAtoms().clone();
        double start = angle(b, atoms);
        for (short target : new short[] {90, -95, 720}) {
          var c = new Conformer(b.toMolecule(null)).translate(1, -2, .25);
          var before = new Conformer(c);
          assertEquals(-1, c.getBondTorsion(r.getBond()));
          b.rotateTo(c, r, target);
          assertEquals(Math.floorMod(target, 360), c.getBondTorsion(r.getBond()));
          check(c, r, target + (PIN ? start + 1 : 0));
          verifySides(before, c, r);
          b.rotateTo(c, r, (short) 180);
          check(c, r, 180 + (PIN ? start + 1 : 0));
          assertArrayEquals(atoms, r.getTorsionAtoms());
        }
        var indexed = new Conformer(b.toMolecule(null));
        b.rotateToIndex(indexed, r, i, 0);
        check(indexed, r, b.getTorsion(i, 0) + (PIN ? start + 1 : 0));
      }
    }
  }

  @Test
  void cachedAngles() {
    var b = base(generator("CCCCCC", null));
    for (var r : b.getRotatableBonds()) {
      var c = new Conformer(b);
      check(c, r, c.getBondTorsion(r.getBond()));
      for (short target : new short[] {-90, 0, 90, 180, 360, 450}) {
        b.rotateTo(c, r, target);
        check(c, r, target);
        var before = new Conformer(c);
        b.rotateTo(c, r, target);
        for (int i = 0; i < c.getSize(); i++)
          assertEquals(0, before.getCoordinates(i).distance(c.getCoordinates(i)));
      }
      verifySides(b, c, r);
    }
  }

  @Test
  void disconnectedPlacement() {
    var g = generator("CCCC.CC.O", null);
    var b = base(g);
    var m = b.getMolecule();
    var groups = new int[m.getAllAtoms()];
    assertEquals(3, m.getFragmentNumbers(groups, false, true));
    var set = new TorsionSet[1];
    var c = g.getNextConformer(set);
    assertNotNull(c);
    var raw = b.deriveConformer(set[0].getTorsionIndexes(), "raw");
    double previousMax = 0;
    var centers = new Coordinates[3];
    for (int k = 0; k < 3; k++) {
      centers[k] = new Coordinates();
      double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
      int n = 0;
      for (int i = 0; i < c.getSize(); i++)
        if (groups[i] == k) {
          centers[k].add(c.getCoordinates(i));
          min = Math.min(min, c.getZ(i));
          max = Math.max(max, c.getZ(i));
          n++;
          for (int j = 0; j < i; j++)
            if (groups[j] == k)
              assertEquals(
                  raw.getCoordinates(i).distance(raw.getCoordinates(j)),
                  c.getCoordinates(i).distance(c.getCoordinates(j)),
                  1e-10);
        }
      centers[k].scale(1. / n);
      if (k > 0) {
        assertEquals(3, min - previousMax, 1e-10);
        assertEquals(centers[0].x, centers[k].x, 1e-10);
        assertEquals(centers[0].y, centers[k].y, 1e-10);
      }
      previousMax = max;
    }
  }

  @Test
  void fragmentMappings() {
    var g = generator("CCCCCOCC", null);
    var b = base(g);
    var m = b.getMolecule();
    var core = new HashSet<Integer>();
    int edges = 0;
    for (var f : g.getRigidFragments()) {
      var inside = new HashSet<Integer>();
      for (int i = 0; i < f.getCoreSize(); i++) {
        int a = f.coreToOriginalAtom(i);
        assertTrue(core.add(a));
        inside.add(a);
        assertSame(
            f.getCoreCoordinates(0, i), f.getExtendedCoordinates(0, f.originalToExtendedAtom(a)));
      }
      var full = new HashSet<>(inside);
      for (int a : inside)
        for (int k = 0; k < m.getAllConnAtoms(a); k++) full.add(m.getConnAtom(a, k));
      assertEquals(full.size(), f.getExtendedSize());
      assertEquals(full.size() - inside.size(), f.getConnectionPointCount());
      edges += f.getConnectionPointCount();
      for (int i = 0; i < f.getExtendedSize(); i++) {
        int a = f.extendedToOriginalAtom(i);
        assertTrue(full.remove(a));
        assertEquals(i, f.originalToExtendedAtom(a));
        if (!inside.contains(a)) continue;
        for (int j = 0; j < i; j++) {
          int d = f.extendedToOriginalAtom(j);
          if (inside.contains(d))
            assertEquals(
                f.getExtendedCoordinates(0, i).distance(f.getExtendedCoordinates(0, j)),
                b.getCoordinates(a).distance(b.getCoordinates(d)),
                1e-10);
        }
      }
      assertTrue(full.isEmpty());
    }
    assertEquals(m.getAllAtoms(), core.size());
    assertEquals(2 * g.getRotatableBondCount(), edges);
  }

  private static double volume(Conformer c) {
    var m = c.getMolecule();
    int[] ids = new int[4];
    for (int i = 0; i < 4; i++) ids[i] = m.getConnAtom(1, i);
    Arrays.sort(ids);
    Coordinates p = c.getCoordinates(ids[3]);
    return c.getCoordinates(ids[0])
        .subC(p)
        .cross(c.getCoordinates(ids[1]).subC(p))
        .dot(c.getCoordinates(ids[2]).subC(p));
  }

  @Test
  void cachedEnantiomers() {
    checkPair("Cl[C@H](F)CC", true);
  }

  private static void checkPair(String text, boolean mirroredFromCache) {
    var cache = RigidFragmentCache.createInstance(null);
    var a = generator(text, cache).getNextConformer();
    int hits = cache.getHitCount();
    var b = generator(text.replace("@", "@@"), cache).getNextConformer();
    assertEquals(hits + (mirroredFromCache ? 2 : 0), cache.getHitCount());
    assertTrue(volume(a) > 5);
    if (mirroredFromCache) {
      assertEquals(-volume(a), volume(b), 1e-9);
    } else {
      assertTrue(volume(b) < -5);
      assertTrue(cache.isEmpty());
      assertEquals(4, cache.getNonCachableCount());
      sameCoordinates(generator(text, null).getNextConformer(), a);
      sameCoordinates(generator(text.replace("@", "@@"), null).getNextConformer(), b);
    }
    for (int i = 0; i < a.getSize(); i++) {
      assertEquals(a.getMolecule().getAtomMass(i), b.getMolecule().getAtomMass(i));
      assertEquals(a.getMolecule().getAtomicNo(i), b.getMolecule().getAtomicNo(i));
    }
    if (text.startsWith("[2H]")) assertEquals(2, a.getMolecule().getAtomMass(0));
    if (text.startsWith("[3H]")) assertEquals(3, a.getMolecule().getAtomMass(0));
  }

  private static void sameCoordinates(Conformer a, Conformer b) {
    assertEquals(a.getSize(), b.getSize());
    for (int i = 0; i < a.getSize(); i++)
      assertEquals(0.0, a.getCoordinates(i).distance(b.getCoordinates(i)), 0.0);
  }

  private static final class MassProbe extends RigidFragmentProvider {
    List<Integer> masses = new ArrayList<>();

    MassProbe(RigidFragmentCache cache) {
      super(123, cache, true);
    }

    @Override
    public void forceFieldInitialize() {}

    @Override
    public boolean forceFieldAllowsOpenValences() {
      return true;
    }

    @Override
    public double forceFieldMinimize(StereoMolecule m) {
      for (int i = 0; i < m.getAllAtoms(); i++)
        if (m.getAtomicNo(i) == 1) masses.add(m.getAtomMass(i));
      return 0;
    }

    List<Integer> ethane(int... labels) {
      masses.clear();
      var m = new SmilesParser().parseMolecule("CC");
      ConformerGenerator.addHydrogenAtoms(m);
      m.setHydrogenProtection(true);
      for (int i = 0; i < labels.length; i++) {
        assertEquals(1, m.getAtomicNo(i + 2));
        m.setAtomMass(i + 2, labels[i]);
      }
      m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
      assertNotNull(createFragment(m, new int[m.getAllAtoms()], 0));
      return masses;
    }
  }

  private static void massAliases() {
    var placeholder = Collections.nCopies(6, 2);
    for (boolean enabled : List.of(false, true)) {
      var cache = enabled ? RigidFragmentCache.createInstance(null) : null;
      var probe = new MassProbe(cache);
      assertEquals(placeholder, probe.ethane());
      boolean hit = enabled && PIN;
      assertEquals(hit ? List.of() : placeholder, probe.ethane(2, 2, 2, 2, 2, 2));
      assertEquals(
          hit ? List.of() : PIN ? placeholder : List.of(1, 0, 0, 0, 0, 0), probe.ethane(1));
      assertEquals(
          hit ? List.of() : PIN ? placeholder : Collections.nCopies(6, 1),
          probe.ethane(1, 1, 1, 1, 1, 1));
      assertEquals(enabled ? List.of() : placeholder, probe.ethane());
      if (enabled) {
        assertEquals(1, cache.size());
        assertEquals(PIN ? 4 : 1, cache.getHitCount());
        assertEquals(PIN ? 0 : 3, cache.getNonCachableCount());
      }
    }
  }

  private static String canonical3D(Conformer c) {
    var m = c.toMolecule(null);
    m.setHydrogenProtection(false);
    m.removeExplicitHydrogens(false);
    m.invalidateHelperArrays(Molecule.cHelperAll);
    return new Canonizer(m, Canonizer.COORDS_ARE_3D).getIDCode();
  }

  // rigidfragment-004
  @Test
  void isotopeStereo() {
    massAliases();
    checkPair("[2H][C@H](F)CC", PIN);
    checkPair("[3H][C@H](F)CC", PIN);
    for (String base : List.of("[2H][C@]([3H])(F)CC", "[3H][C@]([2H])(F)CC")) {
      var cache = RigidFragmentCache.createInstance(null);
      String opposite = base.replace("@", "@@");
      int sign = 1;
      for (String text : List.of(base, opposite)) {
        var parser = new SmilesParser();
        String expected = parser.parseMolecule(text).getIDCode();
        String mirror = parser.parseMolecule(text.equals(base) ? opposite : base).getIDCode();
        assertNotEquals(expected, mirror);
        var uncached = generator(text, null).getNextConformer();
        assertTrue(sign * volume(uncached) > 5);
        assertEquals(expected, canonical3D(uncached));
        var c = generator(text, cache).getNextConformer();
        assertEquals(text.startsWith("[2H]") ? 2 : 3, c.getMolecule().getAtomMass(0));
        assertEquals(text.startsWith("[2H]") ? 3 : 2, c.getMolecule().getAtomMass(2));
        assertTrue((PIN ? -sign : sign) * volume(c) > 5);
        assertEquals(PIN ? mirror : expected, canonical3D(c));
        sign = -1;
      }
      assertEquals(PIN ? 2 : 0, cache.getHitCount());
    }
    // Compare the same D/T input on a cache populated with a different isotope pattern.
    var warmed = RigidFragmentCache.createInstance(null);
    assertNotNull(generator("[2H][C@H](F)CC", warmed).getNextConformer());
    var c = generator("[2H][C@]([3H])(F)CC", warmed).getNextConformer();
    assertTrue(volume(c) > 5);
    assertEquals(
        new SmilesParser().parseMolecule("[2H][C@]([3H])(F)CC").getIDCode(), canonical3D(c));
  }

  private static double corrected(double raw) {
    return 1 - Math.pow(1 - Math.pow(raw, .7), 1 / .7);
  }

  @Test
  void molecularFlexibility() {
    var model = new MolecularFlexibilityCalculator();
    assertNotNull(new TorsionRelevanceHelper());
    assertEquals(0, model.calculateMolecularFlexibility(new StereoMolecule()));
    for (String s : List.of("C", "CCC", "C=C", "c1ccccc1", "C1CCCC1"))
      assertEquals(0, model.calculateMolecularFlexibility(new SmilesParser().parseMolecule(s)));
    // Mirrored COD intervals 48–88, 168–192, 272–312 give gaps 80,80,96.
    double ratio = 9. / 91;
    double empty = 96 + 120 * (1 - Math.pow(ratio, .3)) + 120 * (1 - Math.sqrt(ratio));
    double alkane = (1 + Math.cos(Math.toRadians(empty / 2))) / 2;
    // Two equally weighted peaks. The largest gap runs from 66 to 294.
    double ring = (1 + Math.cos(Math.toRadians(228. / 2))) / 2 * .25;
    for (boolean explicit : new boolean[] {false, true}) {
      for (String s : List.of("CCCC", "CCCCC", "CCCCCC", "C1CCCCC1")) {
        var m = new SmilesParser().parseMolecule(s);
        if (explicit) ConformerGenerator.addHydrogenAtoms(m);
        m.ensureHelperArrays(Molecule.cHelperRings);
        boolean cycle = s.contains("1");
        int n = m.getAtoms();
        var mask = new boolean[m.getBonds()];
        var weights = TorsionRelevanceHelper.getRelevance(m, (boolean[]) null);
        double numerator = 0, denominator = 0;
        for (int i = 0; i < m.getBonds(); i++) {
          int side = Math.min(i + 1, n - i - 1);
          mask[i] = cycle || side > 1;
          double w = cycle ? .33 : side == 1 ? 1. / n : 2. * side / n;
          assertEquals(w, weights[i], 1e-7);
          denominator += w;
          if (mask[i]) numerator += w * (cycle ? ring : alkane);
        }
        var local = model.calculateBondFlexibilities(m, mask);
        for (int i = 0; i < local.length; i++)
          assertEquals(mask[i] ? (cycle ? ring : alkane) : 0, local[i], 1e-7);
        assertEquals(
            corrected(numerator / denominator), model.calculateMolecularFlexibility(m), 2e-7);
        assertArrayEquals(
            new float[local.length],
            model.calculateBondFlexibilities(m, new boolean[local.length]));
      }
    }
  }
}
