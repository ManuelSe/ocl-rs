import static com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.interactions.SplineFunction;
import com.actelion.research.chem.interactions.statistics.*;
import com.actelion.research.util.FastSpline;
import java.net.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class InteractionStatisticsTest {
  private static final boolean PIN = true;
  private static final String RESOURCE =
      "/resources/interactionstatistics/InteractionStatistics.txt";

  @Test
  void typeBits() {
    String[] labels = {
      "NO2",
      "COOR",
      "COO",
      "HNSO2R",
      "SO3",
      "PO3",
      "SO",
      "SO2",
      "HNCO",
      "N=C-N",
      "N-C(-N)=N",
      "N=C-N(Ar)",
      "C=CNX2",
      "C=COH"
    };
    assertEquals(labels.length, FunctionalGroup.values().length);
    for (var group : FunctionalGroup.values()) {
      assertSame(group, FunctionalGroup.valueOf(group.name()));
      int id = group.ordinal() + 1;
      assertEquals(id, group.getId());
      assertEquals(labels[id - 1], group.getString());
      assertTrue(group.toString().contains(group.getString()));
      for (int z : new int[] {6, 7, 8})
        for (int hybrid = 0; hybrid < 4; hybrid++)
          for (int flags = 0; flags < 4; flags++) {
            boolean aromatic = (flags & 1) != 0;
            int type = getAtomType(group, z, aromatic, hybrid, (flags & 2) != 0);
            assertEquals((id << 16) | (flags << 12) | (hybrid << 7) | z, type);
            assertEquals(z, getAtomicNumber(type));
            assertEquals(z == 6, isCarbonInteraction(type));
            assertEquals(aromatic, isAromatic(type));
            assertTrue(getString(type).endsWith("(" + labels[id - 1] + ")"));
          }
    }
    assertArrayEquals(
        new int[] {127, 384, 3584, 4096, 8192, 0xfc000, 511, 0x3fff, 0xfcfff},
        Arrays.stream(AtomPropertyMask.values())
            .mapToInt(m -> AtomPropertyMask.valueOf(m.name()).getMask())
            .toArray());
    assertArrayEquals(
        new int[] {7, 9, 16},
        Arrays.stream(AtomPropertyShift.values())
            .mapToInt(m -> AtomPropertyShift.valueOf(m.name()).getShift())
            .toArray());
    assertArrayEquals(
        new int[] {20, 12, 14},
        Arrays.stream(AtomFlagCount.values())
            .mapToInt(m -> AtomFlagCount.valueOf(m.name()).getCount())
            .toArray());
    assertEquals(392, getGenericDonor());
    assertEquals(392, getGenericAcceptor());
    assertEquals(391, getGenericPosCharge());
    assertEquals((3 << 16) | 264, getGenericNegCharge());
    assertEquals("N.2-3-.St.Ar", getString(263 | 3 << 9 | 3 << 12));
  }

  private static StereoMolecule mol(String s, boolean hydrogens, int level) {
    var m = new SmilesParser().parseMolecule(s);
    if (hydrogens) ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(level);
    return m;
  }

  @Test
  void chemistry() {
    // Atom number, index and assigned group follow the SMILES traversal.
    record Case(String smiles, int atom, int z, int hybrid, int flags, int group) {}
    for (var x :
        List.of(
            new Case("C[N+](=O)[O-]", 1, 7, 2, 0, 1),
            new Case("CC(=O)OC", 3, 8, 3, 2, 2),
            new Case("CC(=O)O", 2, 8, 2, 0, 3),
            new Case("CS(=O)(=O)N", 4, 7, 3, 2, 4),
            new Case("CS(=O)(=O)[O-]", 2, 8, 2, 2, 5),
            new Case("CP(=O)([O-])[O-]", 2, 8, 2, 0, 6),
            new Case("CS(C)=O", 3, 8, 2, 0, 7),
            new Case("CS(=O)(=O)C", 2, 8, 2, 2, 8),
            new Case("CC(=O)N", 3, 7, 3, 2, 9),
            new Case("CC(=N)N", 2, 7, 2, 0, 10),
            new Case("NC(=N)N", 0, 7, 3, 2, 11),
            new Case("c1ncc[nH]1", 1, 7, 2, 1, 12),
            new Case("C=CN", 2, 7, 3, 0, 13),
            new Case("C=CO", 2, 8, 3, 0, 14),
            new Case("c1ccccc1", 0, 6, 2, 1, 0),
            new Case("C#N", 1, 7, 1, 0, 0),
            new Case("CC[NH3+]", 2, 7, 3, 0, 0),
            new Case("FC(F)(F)F", 0, 9, 0, 0, 0)))
      for (boolean explicit : List.of(false, true)) {
        var m = mol(x.smiles, explicit, Molecule.cHelperCIP);
        int expected = x.z | (x.hybrid << 7) | (x.flags << 12) | (x.group << 16);
        assertEquals(expected, getAtomType(m, x.atom), x.smiles);
        var copy = new Molecule3D(m);
        copy.ensureHelperArrays(Molecule.cHelperRings);
        setInteractionTypes(copy);
        assertEquals(expected, copy.getInteractionAtomType(x.atom), x.smiles);
      }
  }

  // interaction-004
  @Test
  void acidHydrogens() {
    record Acid(String text, int group, int oldGroup, int[] oxygen) {}
    for (var acid :
        List.of(
            new Acid("CS(=O)(=O)O", 5, 8, new int[] {2, 3, 4}),
            new Acid("OS(C)(=O)=O", 5, 8, new int[] {0, 3, 4}),
            new Acid("CP(=O)(O)O", 6, 0, new int[] {2, 3, 4}),
            new Acid("OP(C)(O)=O", 6, 0, new int[] {0, 3, 4}),
            new Acid("OP(=O)(O)O", 6, 0, new int[] {0, 2, 3, 4}),
            new Acid("COP(=O)(O)OC", 6, 0, new int[] {3, 4})))
      for (int level :
          List.of(Molecule.cHelperRings, Molecule.cHelperCIP, Molecule.cHelperSymmetrySimple)) {
        var implicit = mol(acid.text, false, level);
        var explicit = mol(acid.text, true, level);
        assertEquals(implicit.getAtoms(), explicit.getAtoms());
        assertTrue(explicit.getAllAtoms() > implicit.getAllAtoms());
        for (int atom : acid.oxygen) {
          assertEquals(8, implicit.getAtomicNo(atom));
          int first = getAtomType(implicit, atom), second = getAtomType(explicit, atom);
          assertEquals(acid.group, first >>> 16);
          assertEquals(PIN ? acid.oldGroup : acid.group, second >>> 16);
          assertEquals(first & 65535, second & 65535);
        }
      }
    for (String text :
        List.of("COP(=O)(OC)OC", "COS(=O)(=O)C", "CS(=O)(=O)O[2H]", "CC(=O)O", "CS(=O)(=O)N")) {
      var a = mol(text, false, Molecule.cHelperRings);
      var b = mol(text, true, Molecule.cHelperRings);
      for (int i = 0; i < a.getAtoms(); i++)
        assertEquals(getAtomType(a, i), getAtomType(b, i), text);
    }
  }

  private static Molecule3D methanol(boolean h) {
    var m = new Molecule3D();
    if (h) m.addAtom(1);
    int c = m.addAtom(6), o = m.addAtom(8);
    m.addBond(c, o, 1);
    if (h) m.addBond(0, o, 1);
    for (int atom = 0; atom < m.getAllAtoms(); atom++) m.setInteractionAtomType(atom, -99);
    return m;
  }

  // interaction-005
  @Test
  void helperSetup() {
    for (boolean h : List.of(false, true)) {
      var m = methanol(h);
      setInteractionTypes(m);
      assertEquals(PIN ? -99 : h ? 392 : 390, m.getInteractionAtomType(0));
      assertEquals(PIN ? -99 : h ? 390 : 392, m.getInteractionAtomType(1));
      if (h) assertEquals(-99, m.getInteractionAtomType(2));
      var neighbors = methanol(h);
      neighbors.ensureHelperArrays(Molecule.cHelperNeighbours);
      if (PIN) {
        assertThrows(NullPointerException.class, () -> setInteractionTypes(neighbors));
        assertThrows(NullPointerException.class, () -> getAtomType(neighbors, 1));
      } else {
        assertEquals(h ? 390 : 392, getAtomType(neighbors, 1));
        setInteractionTypes(neighbors);
        assertEquals(h ? 390 : 392, neighbors.getInteractionAtomType(1));
      }
      for (int l :
          List.of(Molecule.cHelperRings, Molecule.cHelperCIP, Molecule.cHelperSymmetrySimple)) {
        var warm = methanol(h);
        warm.ensureHelperArrays(l);
        setInteractionTypes(warm);
        assertEquals(h ? 392 : 390, warm.getInteractionAtomType(0));
        assertEquals(h ? 390 : 392, warm.getInteractionAtomType(1));
      }
    }
    // The original oxygen at index 2 swaps with the ordinary H at index 0.
    assertEquals(PIN ? 1 : 392, getAtomType(methanol(true), 2));
    var changed = methanol(false);
    changed.ensureHelperArrays(Molecule.cHelperRings);
    int oxygen = changed.addAtom(8);
    changed.addBond(0, oxygen, 1);
    changed.setInteractionAtomType(oxygen, -99);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> setInteractionTypes(changed));
    else setInteractionTypes(changed);
    assertEquals(PIN ? -99 : 392, changed.getInteractionAtomType(oxygen));
  }

  private static long key(int a, int b) {
    return ((long) Math.min(a, b) << 32) | Math.max(a, b);
  }

  private static Map<Long, int[]> rows(String text) {
    Map<Long, int[]> result = new TreeMap<>();
    for (String line : text.lines().toList()) {
      if (line.isBlank()) continue;
      String[] fields = line.split(" ");
      assertEquals(31, fields.length);
      var counts = new int[30];
      for (int i = 0; i < 30; i++) counts[i] = Integer.parseInt(fields[i + 1]);
      assertNull(result.put(Long.parseLong(fields[0]), counts));
    }
    return result;
  }

  private static Map<Long, int[]> table() throws Exception {
    try (var input = InteractionDistanceStatistics.class.getResourceAsStream(RESOURCE)) {
      assertNotNull(input);
      return rows(new String(input.readAllBytes(), StandardCharsets.UTF_8));
    }
  }

  private static double[] density(int[] counts) {
    // The shell volume factor common to all bins cancels on normalization.
    double[] p = new double[30];
    double sum = 0;
    for (int i = 0; i < 30; i++) {
      p[i] = counts[i] / (3.0 * i * i + .25);
      sum += p[i];
    }
    if (sum > 0) for (int i = 0; i < 30; i++) p[i] /= sum;
    return p;
  }

  @Test
  void resourcePotentials() throws Exception {
    var data = table();
    var db = InteractionDistanceStatistics.getInstance();
    assertEquals(2577, data.size());
    assertEquals(data.size(), db.getInteractionClasses());
    assertEquals(data.keySet(), db.getPairPotentials().keySet());
    int generic = 0;
    long total = 0;
    double[] reference = new double[30];
    for (var e : data.entrySet()) {
      var k = e.getKey();
      if ((int) (k >>> 32) < 4096 && (int) (long) k < 4096) {
        generic++;
        var p = density(e.getValue());
        for (int i = 0; i < 30; i++) reference[i] += p[i];
      }
    }
    assertEquals(367, generic);
    for (var e : data.entrySet()) {
      var f = db.getFunction(e.getKey());
      assertSame(db.getPairPotentials().get(e.getKey()), f);
      int[] counts = e.getValue();
      assertArrayEquals(counts, f.getOccurencesArray());
      assertEquals(Arrays.stream(counts).sum(), f.getTotalOccurences());
      total += f.getTotalOccurences();
      double[] p = density(counts);
      for (int i = 0; i < 30; i++) {
        double expected = Math.log((reference[i] / generic + 1e-4) / (p[i] + 1e-4));
        assertEquals(expected, f.getDiscreteValue(.2 * i), 2e-12);
      }
      for (double point : new double[] {.04, 1.85, 3.42, 5.76, 5.96}) {
        double h = 1e-5;
        var fg = f.getFGValue(point);
        double derivative =
            (f.getSpline().value(point + h) - f.getSpline().value(point - h)) / (2 * h);
        assertEquals(fg[0], f.getSpline().value(point));
        assertEquals(derivative, fg[1], 2e-7 * (1 + Math.abs(fg[1])));
      }
    }
    assertEquals(332113788, total);
  }

  private static Long lookup(int a, int b, Map<Long, Integer> counts) {
    int[] masks = {0xfcfff, 0x3fff, 511};
    for (int code : new int[] {0, 1, 10, 11, 20, 2, 21, 12, 22}) {
      long k = key(a & masks[code / 10], b & masks[code % 10]);
      if (counts.getOrDefault(k, 0) > 500 || code == 22 && counts.containsKey(k)) return k;
    }
    return null;
  }

  @Test
  void lookupOrder() throws Exception {
    var db = InteractionDistanceStatistics.getInstance();
    var counts = new HashMap<Long, Integer>();
    var types = new TreeSet<Integer>();
    for (var e : table().entrySet()) {
      long k = e.getKey();
      int a = (int) (k >>> 32), b = (int) k;
      assertTrue(a <= b);
      types.add(a);
      types.add(b);
      assertEquals(k, db.combineIntsToLong(a, b));
      assertEquals(k, db.combineIntsToLong(b, a));
      counts.put(k, Arrays.stream(e.getValue()).sum());
    }
    assertEquals(107, types.size());
    assertEquals(types, new TreeSet<>(db.getAtomTypes()));
    var keys = new HashSet<Integer>();
    int directional = 0;
    for (int a : types) {
      assertEquals(a & 0xfcfff, db.getKey(a));
      keys.add(a & 0xfcfff);
      for (int b : types) {
        Long expected = lookup(a, b, counts);
        assertSame(expected == null ? null : db.getFunction(expected), db.getFunction(a, b));
        if (a < b && !Objects.equals(expected, lookup(b, a, counts))) directional++;
      }
    }
    assertEquals(151, directional);
    assertEquals(keys, db.getAtomKeySet());
    assertNull(db.getFunction(key(0, 0)));
    assertNull(db.getFunction(0, 0));
    assertEquals(1 << 22, db.getKey(1 << 22));
  }

  @Test
  void analyticSpline() {
    var f = new SplineFunction();
    assertArrayEquals(new double[2], f.getFGValue(3.2));
    var coeff = new double[] {1, -2, 3, 4};
    var poly = new FastSpline.Polynome(coeff);
    assertArrayEquals(coeff, poly.getCoefficients());
    f.setSplineFunction(
        new FastSpline(
            new double[] {1, 2, 3},
            new FastSpline.Polynome[] {
              poly, new FastSpline.Polynome(new double[] {6, 16, 15, 4})
            }));
    for (double x : new double[] {0, 1, 1.5, 2, 2.5, 3, 4}) {
      double u = x - 1;
      assertArrayEquals(
          new double[] {1 - 2 * u + 3 * u * u + 4 * u * u * u, -2 + 6 * u + 12 * u * u},
          f.getFGValue(x),
          1e-12);
    }
    f.setDiscreteFunction(new double[] {1, 2, 3});
    assertEquals(1, f.getDiscreteValue(.099));
    assertEquals(2, f.getDiscreteValue(.1));
    assertEquals(3, f.getDiscreteValue(.49));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> f.getDiscreteValue(.51));
    f.setOccurencesArray(new int[] {1, 2, 3});
    assertEquals(6, f.getTotalOccurences());
  }

  public static class Collector {
    public static void export(Path target) throws Exception {
      var db = InteractionDistanceStatistics.getInstance();
      db.addInteraction(6, 8, 0);
      db.addInteraction(8, 6, .1);
      db.addInteraction(6, 8, 5.8);
      db.addInteraction(6, 8, 5.95);
      db.addInteraction(0, 0, 6);
      db.readFromFile();
      db.write(target.toString());
    }
  }

  @TempDir Path temp;

  private static URL source(Class<?> c) {
    return c.getProtectionDomain().getCodeSource().getLocation();
  }

  @Test
  void export() throws Exception {
    var db = InteractionDistanceStatistics.getInstance();
    assertNull(db.getFunction(key(6, 8)));
    Path file = temp.resolve("statistics.txt");
    try (var loader =
        new URLClassLoader(
            new URL[] {
              source(Collector.class),
              source(InteractionDistanceStatistics.class),
              source(Molecule.class)
            },
            ClassLoader.getPlatformClassLoader())) {
      loader
          .loadClass(Collector.class.getName())
          .getMethod("export", Path.class)
          .invoke(null, file);
    }
    var actual = rows(Files.readString(file));
    var expected = table();
    int[] added = new int[30];
    added[0] = added[1] = added[29] = 1;
    assertArrayEquals(added, actual.remove(key(6, 8)));
    assertEquals(expected.keySet(), actual.keySet());
    for (var entry : expected.entrySet())
      assertArrayEquals(entry.getValue(), actual.get(entry.getKey()));
    Path untouched = temp.resolve("original.txt");
    db.write(untouched.toString());
    var original = rows(Files.readString(untouched));
    assertEquals(expected.keySet(), original.keySet());
    for (var entry : expected.entrySet())
      assertArrayEquals(entry.getValue(), original.get(entry.getKey()));
    assertNull(db.getFunction(key(6, 8)));
  }
}
