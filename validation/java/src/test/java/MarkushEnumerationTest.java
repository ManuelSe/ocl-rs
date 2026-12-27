import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MarkushEnumerationTest {
  private static final boolean PIN = true;
  private static final int R1 = 142, R2 = 143;

  private static int r(int number) {
    return Molecule.getAtomicNoFromLabel("R" + number, cPseudoAtomsRGroups);
  }

  // A negative entry separates alternatives in one R-group.
  private static StereoMolecule chain(int... symbols) {
    var m = new StereoMolecule();
    int previous = -1;
    for (int s : symbols) {
      if (s < 0) {
        previous = -1;
        continue;
      }
      int a = m.addAtom(s);
      m.setAtomX(a, a * 1.5);
      if (previous != -1) m.addBond(previous, a, cBondTypeSingle);
      previous = a;
    }
    return m;
  }

  private static MarkushStructure library(StereoMolecule... fragments) {
    return new MarkushStructure(fragments, 1);
  }

  private static List<StereoMolecule> products(MarkushStructure m) {
    var out = new ArrayList<StereoMolecule>();
    for (StereoMolecule p; (p = m.getNextEnumeration()) != null; ) {
      assertTrue(out.size() < 100, "non-terminating enumeration");
      for (int a = 0; a < p.getAllAtoms(); a++) {
        int z = p.getAtomicNo(a);
        assertTrue(z > 0 && (z < 129 || z > 144));
        assertTrue(Double.isFinite(p.getAtomX(a)) && Double.isFinite(p.getAtomY(a)));
      }
      out.add(p);
    }
    assertNull(m.getNextEnumeration());
    return out;
  }

  private static String formula(StereoMolecule m) {
    int[] z = new int[m.getAllAtoms()];
    for (int a = 0; a < z.length; a++) z[a] = m.getAtomicNo(a);
    Arrays.sort(z);
    return Arrays.toString(z);
  }

  private static List<String> counts(MarkushStructure m) {
    return products(m).stream().map(MarkushEnumerationTest::formula).toList();
  }

  private static Exception invalid(MarkushStructure m, String message) {
    Exception ex = assertThrowsExactly(Exception.class, m::validate);
    assertTrue(ex.getMessage().contains(message), ex.getMessage());
    return ex;
  }

  @Test
  void validation() {
    var none = new MarkushStructure(null, 0);
    assertEquals(0, none.getCoreCount());
    assertEquals(0, none.getRGroupCount());
    invalid(none, "core structure");
    assertThrows(IndexOutOfBoundsException.class, () -> none.getCoreStructure(0));
    var core = chain(6, R1);
    invalid(library(core), "Not all used");
    invalid(library(core, chain(0, 6, R2)), "Not all used");
    invalid(library(chain(6, R1, 7), chain(0, 9)), "R1 has multiple");
    invalid(library(core, chain(6, 9)), "no attachment");
    invalid(library(core, chain(0, 6, 0)), "multiple attachment");
    invalid(library(core, chain(6, 0, 9)), "multiple neighbours");
    invalid(library(core, chain(0, 6, R1)), "recursively");
    invalid(library(core, chain(0, 6, R2), chain(0, 6, R1)), "recursively");
  }

  @Test
  void depthAndWarnings() throws Exception {
    for (int depth : new int[] {5, 6}) {
      var m = new MarkushStructure();
      m.addCore(chain(6, R1));
      for (int i = 1; i < depth; i++) m.addRGroup(chain(0, 6, r(i + 1)));
      m.addRGroup(chain(0, 9));
      if (depth == 6) invalid(m, "maximum depth");
      else {
        assertNull(m.validate());
        assertEquals(List.of("[6, 6, 6, 6, 6, 9]"), counts(m));
      }
    }
    var unused = library(chain(6, R1), chain(0, 9), chain(0, 7, -1, 0, 8));
    assertTrue(unused.validate().contains("unreferenced"));
    assertEquals(List.of("[6, 9]"), counts(unused));
    var noGroups = library(chain(6, 8));
    assertNull(noGroups.validate());
    assertEquals(List.of("[6, 8]"), counts(noGroups));
  }

  @Test
  void everyLabel() throws Exception {
    var m = new MarkushStructure();
    for (int i = 1; i <= 16; i++) {
      assertEquals(i <= 3 ? 141 + i : 125 + i, r(i));
      var core = chain(6, r(i));
      var group = chain(0, 9);
      group.setAtomMapNo(1, i, false);
      m.addCore(core);
      m.addRGroup(group);
      assertSame(core, m.getCoreStructure(i - 1));
      assertSame(group, m.getRGroup(i - 1));
    }
    assertEquals(16, m.getCoreCount());
    assertEquals(16, m.getRGroupCount());
    assertNull(m.validate());
    var result = products(m);
    assertEquals(16, result.size());
    for (int i = 0; i < 16; i++) {
      var p = result.get(i);
      assertEquals("[6, 9]", formula(p));
      assertEquals(i + 1, p.getAtomMapNo(1));
    }
  }

  @Test
  void restartAndSerialization() throws Exception {
    var core = chain(6, R1);
    var group = chain(0, 9, -1, 0, 17);
    var m = library(core, group);
    assertNull(m.validate());
    var p = m.getNextEnumeration();
    assertEquals("[6, 9]", formula(p));
    p.setAtomicNo(1, 8);
    assertEquals(9, group.getAtomicNo(1));
    var bytes = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(bytes)) {
      out.writeObject(m);
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
      var copy = (MarkushStructure) in.readObject();
      assertNotSame(core, copy.getCoreStructure(0));
      assertEquals(List.of("[6, 17]"), counts(copy));
    }
    assertEquals(List.of("[6, 17]"), counts(m));
    assertNull(m.validate());
    assertEquals(List.of("[6, 9]", "[6, 17]"), counts(m));
    group.setAtomicNo(1, 35);
    assertNull(m.validate());
    assertEquals(List.of("[6, 35]", "[6, 17]"), counts(m));
  }

  @Test
  void combinations() throws Exception {
    var f = chain(0, 9, -1, 0, 17);
    var g = chain(0, 7, -1, 0, 8);
    var both = library(chain(R1, 6, 6, R2), f, g);
    assertNull(both.validate());
    assertEquals(
        List.of("[6, 6, 7, 9]", "[6, 6, 7, 17]", "[6, 6, 8, 9]", "[6, 6, 8, 17]"), counts(both));
    var same = library(chain(R1, 6, 6, R1), f);
    assertNull(same.validate());
    assertEquals(List.of("[6, 6, 9, 9]", "[6, 6, 17, 17]"), counts(same));
    var separate = new MarkushStructure(new StereoMolecule[] {chain(6, R1), chain(7, R2), f, g}, 2);
    assertNull(separate.validate());
    // The counters run over all referenced groups even when a specific core or branch skips one.
    assertEquals(
        List.of("[6, 9]", "[6, 17]", "[6, 9]", "[6, 17]", "[7, 7]", "[7, 7]", "[7, 8]", "[7, 8]"),
        counts(separate));
    var nested = library(chain(6, R1), chain(0, 9, -1, 0, 6, R2), g);
    assertNull(nested.validate());
    assertEquals(List.of("[6, 9]", "[6, 6, 7]", "[6, 9]", "[6, 6, 8]"), counts(nested));
  }

  @Test
  void isotopeAndPermutation() throws Exception {
    for (int help : new int[] {cHelperNeighbours, cHelperCIP})
      for (boolean reverseCore : List.of(false, true))
        for (boolean reverseGroup : List.of(false, true)) {
          var core = chain(6, 6, R1);
          core.setAtomMass(1, 13);
          core.setAtomMapNo(1, 7, false);
          var group = chain(0, 7, 6);
          group.setAtomCharge(1, 1);
          group.setAtomMass(1, 15);
          group.setAtomMapNo(1, 8, true);
          for (var s : List.of(core, group)) {
            if (s == core ? reverseCore : reverseGroup) {
              s.swapAtoms(0, 2);
              s.swapBonds(0, 1);
            }
            s.ensureHelperArrays(help);
          }
          var m = library(core, group);
          assertNull(m.validate());
          var p = m.getNextEnumeration();
          assertNull(m.getNextEnumeration());
          p.ensureHelperArrays(cHelperNeighbours);
          assertEquals(4, p.getAtoms());
          assertEquals(3, p.getBonds());
          int c = -1, n = -1;
          for (int a = 0; a < 4; a++) {
            if (p.getAtomMass(a) == 13) c = a;
            if (p.getAtomMass(a) == 15) n = a;
          }
          assertTrue(c >= 0 && n >= 0);
          assertEquals(1, p.getBondOrder(p.getBond(c, n)));
          assertEquals(6, p.getAtomicNo(c));
          assertEquals(7, p.getAtomicNo(n));
          assertEquals(7, p.getAtomMapNo(c));
          assertEquals(8, p.getAtomMapNo(n));
          assertTrue(p.isAutoMappedAtom(n));
          assertEquals(1, p.getAtomCharge(n));
          assertEquals(2, p.getAllHydrogens(n));
          assertTrue(p.isMarkedAtom(c));
          assertFalse(p.isMarkedAtom(n));
        }
  }

  @Test
  void emptyGroup() throws Exception {
    for (boolean nested : List.of(false, true)) {
      var m =
          nested ? library(chain(6, R1), chain(0, 6, R2), chain()) : library(chain(6, R1), chain());
      if (PIN) {
        assertNull(m.validate());
        assertThrows(ArrayIndexOutOfBoundsException.class, m::getNextEnumeration);
      } else invalid(m, nested ? "R2 has no substituents" : "R1 has no substituents");
    }
    var unused = library(chain(6, R1), chain(0, 9), chain());
    assertTrue(unused.validate().contains("unreferenced"));
    assertEquals(List.of("[6, 9]"), counts(unused));
  }

  @Test
  void hydrogenChoice() throws Exception {
    for (boolean reverse : List.of(false, true)) {
      var hydrogen = reverse ? chain(1, 0) : chain(0, 1);
      var m = library(chain(6, R1), hydrogen);
      if (PIN) invalid(m, "multiple neighbours");
      else {
        assertNull(m.validate());
        var methane = m.getNextEnumeration();
        methane.ensureHelperArrays(cHelperNeighbours);
        assertEquals(1, methane.getAllAtoms());
        assertEquals(4, methane.getAllHydrogens(0));
      }
    }
    for (int isotope : new int[] {2, 3}) {
      var h = chain(0, 1);
      h.setAtomMass(1, isotope);
      var m = library(chain(6, R1), h);
      assertNull(m.validate());
      var p = m.getNextEnumeration();
      assertEquals(2, p.getAllAtoms());
      assertEquals(isotope, p.getAtomMass(1));
    }
    var mixed = library(chain(6, R1), chain(6, 0, 1));
    if (PIN) assertNull(mixed.validate());
    else invalid(mixed, "multiple neighbours");
  }

  @Test
  void queryChoice() throws Exception {
    for (boolean fragment : List.of(false, true))
      for (boolean nested : List.of(false, true)) {
        var core = chain(6, R1);
        core.setFragment(fragment);
        var q = chain(0, 7);
        q.setAtomList(1, new int[] {7, 8});
        q.setAtomQueryFeature(1, cAtomQFNoMoreNeighbours, true);
        q.setBondQueryFeature(0, cBondQFNotRing, true);
        var m = nested ? library(core, chain(0, 6, R2), q) : library(core, q);
        assertNull(m.validate());
        var result = m.getNextEnumeration();
        int a = result.getAllAtoms() - 1;
        boolean retained = !PIN || fragment;
        assertEquals(retained, result.isFragment());
        assertEquals(
            retained ? cAtomQFNoMoreNeighbours : 0,
            result.getAtomQueryFeatures(a) & cAtomQFNoMoreNeighbours);
        assertEquals(
            retained ? cBondQFNotRing : 0,
            result.getBondQueryFeatures(result.getAllBonds() - 1) & cBondQFNotRing);
        assertArrayEquals(retained ? new int[] {7, 8} : null, result.getAtomList(a));
        assertArrayEquals(new int[] {7, 8}, q.getAtomList(1));
        assertEquals(fragment, core.isFragment());
      }
  }

  // No two ordinary bonds are parallel. Reflecting Y reverses the configuration.
  private static StereoMolecule tetra(int terminal, int wedge, int type, boolean mirror) {
    var m = new StereoMolecule();
    m.addAtom(6);
    int[] elements = {9, 17, 35, terminal};
    double[] x = {1, -.1, -1, .4};
    double[] y = {.12, -1, .22, 1};
    for (int i = 1; i <= 4; i++) {
      int a = m.addAtom(elements[i - 1]);
      m.setAtomX(a, x[i - 1]);
      m.setAtomY(a, y[i - 1] * (mirror ? -1 : 1));
      m.addBond(0, a, wedge == i ? type : cBondTypeSingle);
    }
    return m;
  }

  private static int parity(StereoMolecule m, int atom) {
    m.ensureHelperArrays(cHelperCIP);
    return m.getAtomCIPParity(atom);
  }

  @Test
  void retainedWedge() throws Exception {
    for (int type : new int[] {cBondTypeUp, cBondTypeDown})
      for (boolean mirror : List.of(false, true)) {
        var core = tetra(R1, 1, type, mirror);
        var m = library(core, chain(0, 6));
        assertNull(m.validate());
        var p = m.getNextEnumeration();
        int expected = (type == cBondTypeUp) ^ mirror ? cAtomCIPParityRorM : cAtomCIPParitySorP;
        assertEquals(expected, parity(p, 0));
        assertEquals(expected, parity(tetra(6, 1, type, mirror), 0));
      }
  }

  @Test
  void stereo() throws Exception {
    for (int type : new int[] {cBondTypeUp, cBondTypeDown})
      for (boolean mirror : List.of(false, true)) {
        int expected = (type == cBondTypeUp) ^ mirror ? cAtomCIPParitySorP : cAtomCIPParityRorM;
        assertEquals(expected, parity(tetra(6, 4, type, mirror), 0));
        for (int level : new int[] {cHelperNeighbours, cHelperCIP}) {
          var core = tetra(R1, 4, type, mirror);
          new StereoMolecule(core).validate();
          core.ensureHelperArrays(level);
          var m = library(core, chain(0, 6));
          assertNull(m.validate());
          var p = m.getNextEnumeration();
          assertEquals(PIN ? cAtomCIPParityNone : expected, parity(p, 0));
          var sub = tetra(0, 4, type, mirror);
          new StereoMolecule(sub).validate();
          sub.ensureHelperArrays(level);
          int original = sub.getAtomParity(0);
          var repeated = library(chain(R1, 6, 6, R1), sub);
          for (int repeat = 0; repeat < 2; repeat++) {
            assertNull(repeated.validate());
            var product = repeated.getNextEnumeration();
            int before = type == cBondTypeUp ? cAtomCIPParityRorM : cAtomCIPParitySorP;
            for (int center : new int[] {2, 6})
              assertEquals(PIN ? before : expected, parity(product, center));
            assertEquals(original, sub.getAtomParity(0));
            assertNull(repeated.getNextEnumeration());
          }
        }
        if (!PIN) {
          var symmetric = library(tetra(R1, 4, type, mirror), chain(0, 9));
          assertNull(symmetric.validate());
          var p = symmetric.getNextEnumeration();
          for (int b = 0; b < p.getAllBonds(); b++) assertFalse(p.isStereoBond(b));
          assertEquals(0, parity(p, 0));
          for (int z : new int[] {151, 152}) {
            var nested = library(tetra(R1, 4, type, mirror), chain(0, R2), chain(0, z));
            assertNull(nested.validate());
            assertEquals(
                parity(tetra(z, 4, type, mirror), 0), parity(nested.getNextEnumeration(), 0));
          }
        }
      }
    for (boolean incoming : List.of(false, true))
      for (boolean cis : List.of(false, true))
        for (int level : new int[] {cHelperNeighbours, cHelperCIP}) {
          var alkene = chain(incoming ? 0 : R1, 6, 6, 9);
          alkene.setBondType(1, cBondTypeDouble);
          alkene.setAtomY(0, 1);
          alkene.setAtomY(3, cis ? 1 : -1);
          alkene.ensureHelperArrays(level);
          var m = incoming ? library(chain(6, R1), alkene) : library(alkene, chain(0, 6));
          assertNull(m.validate());
          var p = m.getNextEnumeration();
          p.ensureHelperArrays(cHelperCIP);
          int n = 0;
          for (int b = 0; b < p.getBonds(); b++)
            if (p.getBondOrder(b) == 2) {
              n++;
              assertEquals(
                  PIN && level == cHelperNeighbours
                      ? cBondCIPParityNone
                      : cis ? cBondCIPParityZorM : cBondCIPParityEorP,
                  p.getBondCIPParity(b));
            }
          assertEquals(1, n);
        }
  }
}
