import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StereoBondProjectionTest {
  private static final boolean PIN = true;
  private static final int[] ORDER = {0, 1, 2, 3};
  private static final int[] UP_DOWN = {cBondTypeUp, cBondTypeDown};

  private static int add(StereoMolecule m, int z, double x, double y) {
    int i = m.addAtom(z);
    m.setAtomX(i, x);
    m.setAtomY(i, y);
    return i;
  }

  private static int byLabel(StereoMolecule m, int label) {
    for (int a = 0; a < m.getAllAtoms(); a++) if (m.getAtomMapNo(a) == label) return a;
    throw new AssertionError("missing atom map " + label);
  }

  private static List<int[]> permutations(int n) {
    var result = new ArrayList<int[]>();
    append(result, new int[n], 0);
    return result;
  }

  private static void append(List<int[]> result, int[] order, int index) {
    if (index == order.length) {
      result.add(order.clone());
      return;
    }
    next:
    for (int i = 0; i < order.length; i++) {
      for (int j = 0; j < index; j++) if (order[j] == i) continue next;
      order[index] = i;
      append(result, order, index + 1);
    }
  }

  private static StereoMolecule allene(int z, int type, int[] bonds) {
    var m = new StereoMolecule();
    add(m, 6, -1, 0);
    add(m, 6, 0, 0);
    add(m, 6, 1, 0);
    add(m, 9, -1.5, -1);
    add(m, 17, 1.5, 1);
    add(m, z, -1.5, 1);
    int[][] edges = {{0, 1, 2}, {1, 2, 2}, {0, 3, 1}, {2, 4, 1}, {0, 5, type}};
    for (int i : bonds) m.addBond(edges[i][0], edges[i][1], edges[i][2]);
    for (int i = 0; i < 6; i++) m.setAtomMapNo(i, i + 1, false);
    return m;
  }

  @Test
  void axisWalk() {
    for (int n = 3; n <= 7; n++) {
      var m = new StereoMolecule();
      for (int a = 0; a < n; a++) {
        add(m, 6, a, 0);
        if (a > 0) m.addBond(a - 1, a, cBondTypeDouble);
      }
      m.ensureHelperArrays(cHelperNeighbours);
      for (int a = 0; a < n; a++) {
        assertEquals(n == 3 && a != 1 ? 1 : -1, m.findAlleneCenterAtom(a));
        if (a > 0 && a < n - 1) {
          assertEquals(0, m.findAlleneEndAtom(a, a - 1));
          assertEquals(n - 1, m.findAlleneEndAtom(a, a + 1));
        }
      }
      assertEquals(-1, m.getStereoBond(1));
      assertEquals(-1, m.getAtomPreferredStereoBond(1));
      // Topological cycle guard only. This is not a claim of chemical stability.
      m.addBond(n - 1, 0, cBondTypeDouble);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(-1, m.findAlleneEndAtom(0, 1));
      assertEquals(-1, m.findAlleneEndAtom(0, n - 1));
    }
  }

  @Test
  void alleneReconstruction() throws Exception {
    var orders = permutations(5);
    assertEquals(120, orders.size());
    for (int z : new int[] {1, 151, 152, 35})
      for (int type : UP_DOWN) {
        var ids = new HashSet<String>();
        int n = 0;
        for (var order : orders) {
          var m = allene(z, type, order);
          m.swapAtoms(1, n++ % 6);
          m.ensureHelperArrays(cHelperCIP);
          int center = byLabel(m, 2), left = byLabel(m, 1), right = byLabel(m, 3);
          int wedge = m.getBond(left, byLabel(m, 6));
          assertEquals(center, m.findAlleneCenterAtom(left));
          assertEquals(center, m.findAlleneCenterAtom(right));
          assertEquals(-1, m.findAlleneCenterAtom(center));
          assertEquals(wedge, m.getStereoBond(center));
          assertEquals(wedge, m.getStereoBond(left));
          assertEquals(-1, m.getStereoBond(right));
          int preferred = m.getAtomPreferredStereoBond(center);
          assertTrue(preferred >= 0);
          assertEquals(1, m.getBondOrder(preferred));
          if (z != 35) assertEquals(wedge, preferred);
          int expected =
              (type == cBondTypeUp) ^ (z == 35) ? cAtomCIPParityRorM : cAtomCIPParitySorP;
          assertEquals(expected, m.getAtomCIPParity(center));
          String before = m.getIDCode();
          ids.add(before);
          if (n % 2 == 0) m.setStereoBondsFromParity();
          else m.setStereoBondFromAtomParity(center);
          m.invalidateHelperArrays(cHelperBitsStereo);
          m.ensureHelperArrays(cHelperCIP);
          m.validate();
          assertEquals(preferred, m.getStereoBond(center));
          assertEquals(expected, m.getAtomCIPParity(center));
          assertEquals(before, m.getIDCode());
        }
        assertEquals(1, ids.size());
      }
  }

  @Test
  void stripHydrogen() {
    for (int z : new int[] {1, 151, 152, 35})
      for (int type : UP_DOWN)
        for (int level :
            new int[] {cHelperNeighbours, cHelperRings, cHelperCIP, cHelperSymmetrySimple}) {
          var m = allene(z, type, new int[] {4, 0, 1, 3, 2});
          m.ensureHelperArrays(level);
          int b = m.getStereoBond(1);
          assertTrue(b >= 0);
          m.convertStereoBondsToSingleBonds(1);
          boolean remains = PIN && z == 1;
          assertEquals(remains ? type : cBondTypeSingle, m.getBondType(b));
          assertEquals(remains ? b : -1, m.getStereoBond(1));
          m.invalidateHelperArrays(cHelperBitsStereo);
          m.ensureHelperArrays(cHelperCIP);
          assertEquals(remains, m.getAtomParity(1) != cAtomParityUnknown);
          assertEquals(6, m.getAllAtoms());
          assertEquals(5, m.getAllBonds());
        }
  }

  @Test
  void directedWedge() {
    var m = allene(6, cBondTypeUp, new int[] {0, 1, 2, 3, 4});
    m.setBondAtom(0, 4, 5);
    m.setBondAtom(1, 4, 0);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(4, m.getStereoBond(5));
    assertEquals(-1, m.getStereoBond(1));
    m.convertStereoBondsToSingleBonds(1);
    assertTrue(m.isStereoBond(4, 5));
    m.convertStereoBondsToSingleBonds(5);
    assertFalse(m.isStereoBond(4));
  }

  // Direction codes in the public output array are south, west, north, east.
  private static StereoMolecule cross(
      int[] order, int[] bonds, int type, double radians, int implicit) {
    var m = new StereoMolecule();
    m.addAtom(6);
    int[] id = new int[4], elements = {9, 17, 35, 53};
    for (int d : order)
      if (d != implicit) {
        double angle = -d * Math.PI / 2 + radians;
        id[d] = add(m, elements[d], StrictMath.sin(angle), StrictMath.cos(angle));
      }
    for (int d : bonds) if (d != implicit) m.addBond(0, id[d], d % 2 == 1 ? type : cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static int projection(StereoMolecule m, int[] directions) {
    int n = m.getAllConnAtoms(0);
    var order = new int[n];
    var angles = new double[n];
    for (int i = 0; i < n; i++) {
      int a = m.getConnAtom(0, i);
      order[a - 1] = i;
      angles[a - 1] = m.getBondAngle(a, 0);
    }
    return m.getFisherProjectionParity(0, order, angles, directions);
  }

  // In the S,W,N,E ordering with the horizontal pair toward us, the lowest
  // CIP ligand (south) points away. E → N → W is counterclockwise.
  private static int indexParity(int[] order, int type) {
    boolean even = type == cBondTypeUp;
    for (int i = 1; i < 4; i++) for (int j = 0; j < i; j++) if (order[i] < order[j]) even = !even;
    return even ? cAtomParity2 : cAtomParity1;
  }

  @Test
  void recognition() {
    var permutations = permutations(4);
    int count = 0;
    for (int implicit : new int[] {-1, 1, 3})
      for (double degrees : new double[] {-4.99, 0, 4.99})
        for (int[] a : permutations)
          for (int[] b : permutations)
            for (int type : UP_DOWN) {
              if (implicit >= 0 && (a[3] != implicit || b[3] != implicit)) continue;
              var m = cross(a, b, type, Math.toRadians(degrees), implicit);
              int expected = indexParity(a, type);
              int[] directions = new int[m.getAllConnAtoms(0)];
              assertEquals(expected, projection(m, directions));
              assertArrayEquals(Arrays.copyOf(a, directions.length), directions);
              assertEquals(expected, projection(m, null));
              m.ensureHelperArrays(cHelperCIP);
              assertEquals(expected, m.getAtomParity(0));
              int cip =
                  (type == cBondTypeUp) ^ (implicit >= 0) ? cAtomCIPParitySorP : cAtomCIPParityRorM;
              assertEquals(cip, m.getAtomCIPParity(0));
              count++;
            }
    assertEquals(3888, count);
  }

  @Test
  void fischerRoundTrip() throws Exception {
    var orders = permutations(4);
    int count = 0;
    for (int implicit : new int[] {-1, 1, 3})
      for (int[] a : orders)
        for (int[] b : orders)
          for (int type : UP_DOWN) {
            if (implicit >= 0 && (a[3] != implicit || b[3] != implicit)) continue;
            var m = cross(a, b, type, 0, implicit);
            m.ensureHelperArrays(cHelperCIP);
            int parity = indexParity(a, type);
            String before = m.getIDCode();
            if (PIN)
              assertEquals(
                  StereoMolecule.VALIDATION_ERROR_AMBIGUOUS_CONFIGURATION,
                  assertThrowsExactly(Exception.class, m::validate).getMessage());
            else m.validate();
            if (count++ % 2 == 0) m.setStereoBondsFromParity();
            else m.setStereoBondFromAtomParity(0);
            m.invalidateHelperArrays(cHelperBitsStereo);
            m.ensureHelperArrays(cHelperCIP);
            assertEquals(parity, m.getAtomParity(0));
            assertEquals(before, m.getIDCode());
            assertEquals(PIN ? cAtomParityUnknown : parity, projection(m, null));
            if (!PIN) m.validate();
          }
    assertEquals(1296, count);
  }

  @Test
  void unspecifiedAndDistorted() {
    var plain = cross(ORDER, ORDER, cBondTypeSingle, 0, -1);
    assertEquals(cAtomParityUnknown, projection(plain, null));
    plain.ensureHelperArrays(cHelperCIP);
    assertEquals(cAtomParityUnknown, plain.getAtomParity(0));
    plain.setStereoBondsFromParity();
    assertEquals(-1, plain.getStereoBond(0));
    for (double degrees : new double[] {-5.01, 5.01, 45}) {
      var m = cross(ORDER, ORDER, cBondTypeUp, Math.toRadians(degrees), -1);
      assertEquals(cAtomParityUnknown, projection(m, null));
      assertThrows(Exception.class, m::validate);
    }
    for (int type : new int[] {cBondTypeSingle, cBondTypeDown}) {
      var m = cross(ORDER, ORDER, cBondTypeUp, 0, -1);
      m.setBondType(3, type);
      m.ensureHelperArrays(cHelperRings);
      assertEquals(cAtomParityUnknown, projection(m, null));
      assertThrows(Exception.class, m::validate);
    }
    var parallel = cross(ORDER, ORDER, cBondTypeSingle, 0, -1);
    parallel.setBondType(0, cBondTypeDown);
    parallel.ensureHelperArrays(cHelperRings);
    assertEquals(cAtomParityUnknown, projection(parallel, null));
    assertEquals(
        StereoMolecule.VALIDATION_ERROR_AMBIGUOUS_CONFIGURATION,
        assertThrowsExactly(Exception.class, parallel::validate).getMessage());
  }

  @Test
  void biarylSelection() throws Exception {
    for (int p : new int[] {cBondParityEor1, cBondParityZor2})
      for (boolean reverse : List.of(false, true)) {
        var parser = new SmilesParser();
        parser.setRandomSeed(42);
        var m = parser.parseMolecule("c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1");
        if (reverse) {
          m.swapAtoms(0, 3);
          m.swapBonds(0, 4);
        }
        m.ensureHelperArrays(cHelperCIP);
        int axis = reverse ? 0 : 4;
        assertTrue(m.isBINAPChiralityBond(axis));
        int b = m.getBondPreferredStereoBond(axis);
        assertTrue(b >= 0 && b != axis);
        assertEquals(1, m.getBondOrder(b));
        m.setBondParity(axis, p, false);
        m.setStereoBondFromBondParity(axis);
        assertTrue(m.isStereoBond(b));
        m.invalidateHelperArrays(cHelperBitsStereo);
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(p, m.getBondParity(axis));
        m.validate();
      }
  }

  @Test
  void alkenePartners() {
    int count = 0;
    for (int[] order : permutations(4))
      for (int mask : new int[] {5, 6, 9, 10, 7, 11, 13, 14, 15})
        for (int sign : new int[] {-1, 1})
          for (boolean flip : List.of(false, true)) {
            var m = new StereoMolecule();
            add(m, 6, 0, 0);
            add(m, 6, 2, 0);
            int axis = m.addBond(flip ? 1 : 0, flip ? 0 : 1, cBondTypeDouble);
            int[] id = {-1, -1, -1, -1}, zs = {9, 17, 35, 53};
            for (int i : order)
              if ((mask & (1 << i)) != 0) {
                id[i] = add(m, zs[i], i < 2 ? -1 : 3, sign * (i % 2 == 0 ? 1 : -1));
                m.addBond(i / 2, id[i], cBondTypeSingle);
              }
            m.ensureHelperArrays(cHelperParities);
            for (int i = 0; i < 4; i++)
              if (id[i] != -1) assertEquals(id[i ^ 2], m.getZNeighbour(id[i], axis));
            assertEquals(-1, m.getZNeighbour(0, axis));
            assertEquals(-1, m.getZNeighbour(1, 1));
            int balance = Integer.bitCount(mask & 5) - Integer.bitCount(mask & 10);
            assertEquals((flip ? -1 : 1) * sign * balance * 16, m.getPreferredDoubleBondSide(axis));
            count++;
          }
    assertEquals(864, count);
  }

  @Test
  void unknownAxis() throws Exception {
    for (int marked : new int[] {0, 1, -1}) {
      var parser = new SmilesParser();
      parser.setRandomSeed(42);
      var m = parser.parseMolecule("c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1");
      int axis = 4;
      m.ensureHelperArrays(cHelperRings);
      assertTrue(m.isBINAPChiralityBond(axis));
      for (int i = 0; i < 2; i++)
        m.setAtomConfigurationUnknown(m.getBondAtom(i, axis), i == marked);
      if (marked >= 0) m.validate();
      else
        assertEquals(
            StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED,
            assertThrowsExactly(Exception.class, m::validate).getMessage());
      for (int i = 0; i < 2; i++)
        assertEquals(i == marked && !PIN, m.isAtomConfigurationUnknown(m.getBondAtom(i, axis)));
      m.ensureHelperArrays(cHelperSymmetrySimple);
      assertEquals(cBondParityUnknown, m.getBondParity(axis));
      for (int i = 0; i < 2; i++) {
        assertEquals(i == marked && !PIN, m.isAtomConfigurationUnknown(m.getBondAtom(i, axis)));
        assertEquals(PIN || marked < 0, m.getStereoProblem(m.getBondAtom(i, axis)));
      }
      if (PIN || marked < 0)
        assertEquals(
            StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED,
            assertThrowsExactly(Exception.class, m::validate).getMessage());
      else m.validate();
    }
    var tetra = new SmilesParser().parseMolecule("CC(F)Cl");
    tetra.validate();
    tetra.ensureHelperArrays(cHelperSymmetrySimple);
    assertTrue(tetra.isAtomConfigurationUnknown(1));
    tetra.validate();
  }
}
