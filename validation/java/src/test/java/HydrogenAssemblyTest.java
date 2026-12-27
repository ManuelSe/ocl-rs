import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.HydrogenAssembler;
import java.util.*;
import org.junit.jupiter.api.Test;

class HydrogenAssemblyTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(55);
    var m = parser.parseMolecule(s);
    assertNotNull(m, s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    if (m.getAllAtoms() == 1) m.getAtomCoordinates(0).set(1, 2, 3);
    return m;
  }

  private static double angle(Coordinates a, Coordinates o, Coordinates b) {
    double x = a.x - o.x, y = a.y - o.y, z = a.z - o.z;
    double u = b.x - o.x, v = b.y - o.y, w = b.z - o.z;
    double cosine =
        (x * u + y * v + z * w) / Math.sqrt((x * x + y * y + z * z) * (u * u + v * v + w * w));
    return Math.toDegrees(Math.acos(Math.max(-1, Math.min(1, cosine))));
  }

  private static void coordinates(Coordinates a, Coordinates b) {
    assertArrayEquals(new double[] {a.x, a.y, a.z}, new double[] {b.x, b.y, b.z}, 0);
  }

  private static void isolated(String s, int required, double nominalAngle, boolean discrepancy) {
    int placed = PIN && discrepancy && required == 4 ? 5 : required;
    int reported = PIN && discrepancy ? 0 : required;
    for (boolean bulk : new boolean[] {false, true}) {
      var m = molecule(s);
      var h = new HydrogenAssembler(m);
      int charge = m.getAtomCharge(0);
      assertEquals(required, m.getImplicitHydrogens(0), s);
      var p = h.getImplicitHydrogenPositions(0);
      assertEquals(1, m.getAllAtoms());
      assertEquals(0, m.getAllBonds());
      assertEquals(placed, p.size(), s);
      Coordinates centre = m.getAtomCoordinates(0);
      for (int i = 0; i < required; i++) {
        assertTrue(centre.distance(p.get(i)) > 0.5, s);
        assertEquals(centre.distance(p.get(0)), centre.distance(p.get(i)), 1e-12, s);
        for (int j = 0; j < i; j++) {
          double expected = PIN && s.equals("[BH4-]") ? (j == 0 ? 90 : 120) : nominalAngle;
          assertEquals(expected, angle(p.get(i), centre, p.get(j)), 0.1, s);
        }
      }
      if (placed > required) assertTrue(p.get(1).distance(p.get(4)) < 0.001);
      assertEquals(reported, bulk ? h.addImplicitHydrogens() : h.addImplicitHydrogens(0), s);
      assertEquals(placed + 1, m.getAllAtoms(), s);
      assertEquals(placed, m.getAllBonds(), s);
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(charge, m.getAtomCharge(0));
      assertEquals(placed, m.getAllConnAtoms(0));
      for (int i = 0; i < placed; i++) {
        assertEquals(1, m.getAtomicNo(i + 1));
        assertEquals(1, m.getBondOrder(m.getBond(0, i + 1)));
        coordinates(p.get(i), m.getAtomCoordinates(i + 1));
      }
      assertEquals(0, h.addImplicitHydrogens());
    }
  }

  @Test
  void isolatedCounts() {
    for (String s : List.of("C", "[NH4+]", "[SiH4]", "[BH4-]")) isolated(s, 4, 109.47122, true);
    isolated("O", 2, 104.45, true);
    isolated("S", 2, 92.1, true);
    isolated("B", 3, 120, true);
    isolated("N", 3, 109.47, true);
    var m = molecule("O.CC");
    assertEquals(PIN ? 6 : 8, new HydrogenAssembler(m).addImplicitHydrogens());
    assertEquals(11, m.getAllAtoms());
  }

  @Test
  void zeroAndOne() {
    isolated("[Ne]", 0, 0, false);
    isolated("[Cl-]", 0, 0, false);
    isolated("[OH-]", 1, 0, false);
    isolated("F", 1, 0, false);
    isolated("Cl", 1, 0, false);
  }

  private static StereoMolecule linear(double x, double y, double z) {
    var m = molecule("CC#N");
    for (int i = 0; i < 3; i++) m.getAtomCoordinates(i).set(i * x, i * y, i * z);
    return m;
  }

  private static void methyl(StereoMolecule m, boolean broken) {
    var a = new HydrogenAssembler(m);
    var h = a.getImplicitHydrogenPositions(0);
    assertEquals(3, h.size());
    var p = m.getAtomCoordinates(0);
    var q = m.getAtomCoordinates(1);
    double[] lengths = h.stream().mapToDouble(p::distance).sorted().toArray();
    if (broken) {
      assertTrue(lengths[2] - lengths[0] > 0.2);
      assertTrue(Math.abs(angle(h.get(0), p, q) - 109) > 10);
    } else {
      assertEquals(lengths[0], lengths[2], 1e-12);
      for (int i = 0; i < 3; i++) {
        assertEquals(109, angle(h.get(i), p, q), 1e-10);
        assertEquals(109.938, angle(h.get(i), p, h.get((i + 1) % 3)), 0.001);
      }
    }
    assertEquals(3, a.addImplicitHydrogens(0));
    for (int i = 0; i < h.size(); i++) coordinates(h.get(i), m.getAtomCoordinates(i + 3));
  }

  @Test
  void linearAxis() {
    methyl(linear(.6, .7, .8), PIN);
    methyl(linear(1, 0, 0), PIN);
    var m = molecule("N");
    m.getAtomCoordinates(0).set(.6, .7, .8);
    var h = new HydrogenAssembler(m).getImplicitHydrogenPositions(0);
    var p = m.getAtomCoordinates(0);
    double[] lengths = h.stream().mapToDouble(p::distance).sorted().toArray();
    if (PIN) assertTrue(lengths[2] - lengths[0] > 0.1);
    else assertEquals(lengths[0], lengths[2], 1e-12);
  }

  @Test
  void axisControls() {
    methyl(linear(0, 1.45, 0), false);
    methyl(linear(0, 0, -1.45), false);
    var m = molecule("CCC");
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(1.5, 0, 0);
    m.getAtomCoordinates(2).set(2, 1.4, 0);
    methyl(m, false);
  }

  @Test
  void previewFailure() {
    for (boolean bulk : new boolean[] {false, true}) {
      var m = molecule("CC");
      var h = new HydrogenAssembler(m);
      assertThrows(IndexOutOfBoundsException.class, () -> h.getImplicitHydrogenPositions(-1));
      assertEquals(2, m.getAllAtoms());
      int added = bulk ? h.addImplicitHydrogens() : h.addImplicitHydrogens(0);
      assertEquals(bulk ? (PIN ? 12 : 6) : 3, added);
      assertEquals(PIN ? 2 : 2 + added, m.getAllAtoms());
      assertEquals(PIN ? 1 : 1 + added, m.getAllBonds());
    }
  }

  @Test
  void previewIsolation() {
    var m = molecule("CC");
    var h = new HydrogenAssembler(m);
    var centre = new Coordinates(m.getAtomCoordinates(0));
    var p = h.getImplicitHydrogenPositions(0);
    assertEquals(3, p.size());
    var original = new Coordinates(p.get(0));
    p.get(0).set(101, 102, 103);
    p.clear();
    var again = h.getImplicitHydrogenPositions(0);
    assertEquals(3, again.size());
    coordinates(original, again.get(0));
    coordinates(centre, m.getAtomCoordinates(0));
    assertEquals(2, m.getAllAtoms());
    assertEquals(3, h.addImplicitHydrogens(0));
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertTrue(h.getImplicitHydrogenPositions(0).isEmpty());
    assertEquals(0, h.addImplicitHydrogens(0));
    assertEquals(3, h.addImplicitHydrogens());
    assertEquals(8, m.getAllAtoms());
  }

  private static void assembly(String s, int... expected) {
    var m = molecule(s);
    assertEquals(expected.length, m.getAllAtoms(), s);
    int total = Arrays.stream(expected).sum();
    int oldBonds = m.getAllBonds();
    var h = new HydrogenAssembler(m);
    List<Coordinates> original = new ArrayList<>();
    int[] mass = new int[expected.length];
    int[] charge = new int[expected.length];
    for (int i = 0; i < expected.length; i++) {
      original.add(new Coordinates(m.getAtomCoordinates(i)));
      mass[i] = m.getAtomMass(i);
      charge[i] = m.getAtomCharge(i);
      assertEquals(expected[i], m.getImplicitHydrogens(i), s);
      assertEquals(expected[i], h.getImplicitHydrogenPositions(i).size(), s);
    }
    assertEquals(total, h.addImplicitHydrogens(), s);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(expected.length + total, m.getAllAtoms(), s);
    assertEquals(oldBonds + total, m.getAllBonds());
    int[] added = new int[expected.length];
    for (int i = expected.length; i < m.getAllAtoms(); i++) {
      assertEquals(1, m.getAtomicNo(i));
      assertEquals(0, m.getAtomMass(i));
      assertEquals(1, m.getAllConnAtoms(i));
      int parent = m.getConnAtom(i, 0);
      assertTrue(parent < expected.length);
      added[parent]++;
      assertEquals(1, m.getBondOrder(m.getConnBond(i, 0)));
      double distance = m.getAtomCoordinates(i).distance(m.getAtomCoordinates(parent));
      assertTrue(distance > 0.5 && distance < 1.6, s + " " + distance);
    }
    assertArrayEquals(expected, added, s);
    for (int i = 0; i < expected.length; i++) {
      coordinates(original.get(i), m.getAtomCoordinates(i));
      assertEquals(mass[i], m.getAtomMass(i));
      assertEquals(charge[i], m.getAtomCharge(i));
      assertEquals(0, m.getImplicitHydrogens(i));
    }
    assertEquals(0, h.addImplicitHydrogens());
  }

  @Test
  void formulaAndIsotopeConservation() {
    assembly("CC", 3, 3);
    assembly("C=C", 2, 2);
    assembly("C#C", 1, 1);
    assembly("C#N", 1, 0);
    assembly("C=O", 2, 0);
    assembly("N#N", 0, 0);
    assembly("CCO", 3, 2, 1);
    assembly("CCN", 3, 2, 2);
    assembly("CC(=O)N", 3, 0, 0, 2);
    assembly("CC(=O)O", 3, 0, 0, 1);
    assembly("CC(C)C", 3, 1, 3, 3);
    assembly("CNC", 3, 1, 3);
    assembly("C[NH3+]", 3, 3);
    assembly("C1CCCCC1", 2, 2, 2, 2, 2, 2);
    assembly("c1ccccc1", 1, 1, 1, 1, 1, 1);
    assembly("[2H]O", 0, 1);
    assembly("[2H]O[3H]", 0, 0, 0);
    assembly("[2H]N([3H])C", 0, 0, 0, 3);
    assembly("C[13CH2]O", 3, 2, 1);
    assembly("ClCCl", 0, 2, 0);
    assembly("ClC(Cl)Cl", 0, 1, 0, 0);
  }

  @Test
  void smallMoleculeGeometry() {
    for (String s : List.of("C=C", "C#C", "CC")) {
      var m = molecule(s);
      var a = new HydrogenAssembler(m);
      double expected = s.equals("C=C") ? 120 : s.equals("C#C") ? 180 : 109.5;
      for (int i = 0; i < 2; i++) {
        var p = m.getAtomCoordinates(i);
        for (var h : a.getImplicitHydrogenPositions(i))
          assertEquals(expected, angle(h, p, m.getAtomCoordinates(1 - i)), 1e-5, s);
      }
    }
  }
}
