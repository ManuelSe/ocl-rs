import static com.actelion.research.chem.ExtendedMoleculeFunctions.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ExtendedGraphFunctionsTest {
  private static final boolean PIN = true;
  private static final int FAR = 99;

  private static StereoMolecule mol(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(87);
    StereoMolecule m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule graph(int n, int edges, int nitrogen) {
    StereoMolecule m = new StereoMolecule();
    for (int a = 0; a < n; a++) {
      m.addAtom(((nitrogen >> a) & 1) == 0 ? 6 : 7);
      m.setAtomMapNo(a, a + 1, false);
    }
    int k = 0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        if (((edges >> k++) & 1) != 0) m.addBond(i, j, cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  // Independent all-pairs shortest paths, optionally removing one vertex.
  private static int[][] distances(int n, int edges, int removed) {
    int[][] d = new int[n][n];
    int bit = 0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        boolean edge = ((edges >> bit++) & 1) != 0;
        d[i][j] = d[j][i] = edge && i != removed && j != removed ? 1 : FAR;
      }
    for (int k = 0; k < n; k++)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) d[i][j] = Math.min(d[i][j], d[i][k] + d[k][j]);
    return d;
  }

  private static boolean touches(int[][] d, int a, int mask) {
    for (int j = 0; j < d.length; j++) if (d[a][j] == 1 && ((mask >> j) & 1) != 0) return true;
    return false;
  }

  private static int[] subset(int n, int mask) {
    int[] out = new int[Integer.bitCount(mask)];
    int k = 0;
    for (int a = 0; a < n; a++) if (((mask >> a) & 1) != 0) out[k++] = a;
    return out;
  }

  @Test
  void pathsAndCuts() {
    int count = 0;
    for (int n = 1; n <= 4; n++)
      for (int edges = 0; edges < (1 << (n * (n - 1) / 2)); edges++) {
        count++;
        StereoMolecule m = graph(n, edges, 0);
        int[][] d = distances(n, edges, -1),
            actual = getTopologicalDistanceMatrix(m),
            reuse = new int[n][n];
        int max = 0;
        boolean connected = true, any = false, all = true;
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++) {
            boolean linked = d[i][j] == 1;
            assertEquals(linked, getBondNo(m, i, j) >= 0);
            assertEquals(linked ? 1 : -1, getBondOrder(m, i, j));
            assertEquals(linked ? cBondTypeSingle : -1, getBondType(m, i, j));
            assertEquals(linked ? cBondParityNone : -1, getBondParity(m, i, j));
            assertFalse(isPseudoParity(m, i, j));
            int expected = d[i][j] == FAR ? -1 : d[i][j];
            assertEquals(expected, getTopologicalDistance(m, i, j));
            assertEquals(expected, actual[i][j]);
            if (expected == -1) connected = false;
            max = Math.max(expected, max);
          }
        assertEquals(max, getMaximumTopologicalDistance(actual));
        for (int limit = n; limit >= 0; limit--) {
          assertSame(reuse, getNumberOfBondsBetweenAtoms(m, limit, reuse));
          for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) assertEquals(d[i][j] <= limit ? d[i][j] : -1, reuse[i][j]);
        }
        for (int a = 0; a < n; a++) {
          int[][] without = distances(n, edges, a);
          boolean ring = false, cut = false;
          for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
              if (i != a && j != a) {
                if (without[i][j] == FAR) cut = true;
                else if (d[i][a] == 1 && d[j][a] == 1) ring = true;
              }
          if (connected) assertEquals(cut, isOnlyLinkingAtom(m, a));
          else {
            int root = a;
            assertThrows(RuntimeException.class, () -> isOnlyLinkingAtom(m, root));
          }
          assertEquals(ring, m.isRingAtom(a));
          any |= ring;
          all &= ring;
        }
        assertEquals(any, isRingInMolecule(m));
        assertEquals(all, isRingExclusively(m));
      }
    assertEquals(75, count);
  }

  @Test
  void atomSelections() {
    int count = 0;
    HashSet<Integer> carbon = new HashSet<>(Set.of(6));
    for (int n = 1; n <= 4; n++)
      for (int edges = 0; edges < (1 << (n * (n - 1) / 2)); edges++) {
        int[][] d = distances(n, edges, -1);
        for (int nitrogen = 0; nitrogen < (1 << n); nitrogen++) {
          count++;
          StereoMolecule m = graph(n, edges, nitrogen);
          int numN = Integer.bitCount(nitrogen), numC = n - numN;
          assertEquals(numN, getNumHeteroAtoms(m));
          assertEquals(numN, getNumQueryAtoms(m, new int[] {7, 7, 8}));
          assertEquals(numC, getNumCarbonAtoms(m));
          assertEquals(n, getNumHeavyAtoms(m));
          assertEquals(n, getNumNonHydrogenAtoms(m));
          assertEquals(numC, getNumNonHydrogenAtoms(m, 7));
          assertEquals(Integer.bitCount(edges), getNumBondsNoHydrogen(m));
          assertEquals(numC > 0, containsAtLeastOneAtomicNumbersFromHashSet(m, carbon));
          assertEquals(numN == 0, containsSolelyAtomicNumbersFromHashSet(m, carbon));
          int touching = 0;
          boolean minimum = true;
          for (int a = 0; a < n; a++) {
            boolean isN = ((nitrogen >> a) & 1) != 0, near = touches(d, a, nitrogen);
            if (near) touching |= 1 << a;
            assertEquals(isN, isHetero(m, a));
            assertEquals(!isN && near, isCarbonConnected2Hetero(m, a));
            assertEquals(!isN && !near, isAliphaticAtom(m, a));
            int degree = 0;
            for (int j = 0; j < n; j++) if (d[a][j] == 1) degree++;
            if (!isN && degree < 2) minimum = false;
          }
          assertEquals(minimum, isCarbonTwoValencesMinimum(m));
          for (int mask = 0; mask < (1 << n); mask++) {
            int[] atoms = subset(n, mask);
            assertEquals((mask & nitrogen) != 0, containsHeteroAtom(m, atoms));
            assertEquals((mask & touching) != 0, isConnected2Hetero(m, atoms));
            for (int a = 0; a < n; a++)
              assertEquals(!touches(d, a, mask & ~nitrogen), isIsolatedCarbon(m, a, atoms));
          }
        }
      }
    assertEquals(1098, count);
  }

  @Test
  void carbonPairs() {
    for (String smiles : new String[] {"C1OCCO1", "C1OCO1.CC", "C1NCCN1"}) {
      StereoMolecule m = mol(smiles);
      assertEquals(PIN, isCarbonOnlyConnected2Hetero(m));
      for (int i = 0; i < m.getAtoms() / 2; i++) m.swapAtoms(i, m.getAtoms() - 1 - i);
      m.ensureHelperArrays(cHelperRings);
      assertFalse(isCarbonOnlyConnected2Hetero(m));
    }
    assertTrue(isCarbonOnlyConnected2Hetero(mol("C1OCO1")));
    assertTrue(isCarbonOnlyConnected2Hetero(mol("NCO")));
    assertFalse(isCarbonOnlyConnected2Hetero(mol("CCO")));
  }

  private static StereoMolecule valence(int element, int charge, int... orders) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(element);
    m.setAtomCharge(0, charge);
    for (int order : orders)
      m.addBond(0, m.addAtom(order == 2 ? 8 : 6), order == 2 ? cBondTypeDouble : cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  @Test
  void valenceFilter() {
    for (int[] orders : new int[][] {{1, 1, 1, 1, 1}, {1, 2, 2}}) {
      assertEquals(!PIN, containsFiveBindingNitrogenWithoutCharge(valence(7, 0, orders)));
      assertEquals(PIN, containsFiveBindingNitrogenWithoutCharge(valence(5, 0, orders)));
      assertFalse(containsFiveBindingNitrogenWithoutCharge(valence(7, 1, orders)));
      assertFalse(containsFiveBindingNitrogenWithoutCharge(valence(6, 0, orders)));
      assertTrue(containsFiveBindingCarbon(valence(6, 0, orders)));
    }
    assertFalse(containsFiveBindingCarbon(valence(6, 0, 1, 1, 2)));
    assertFalse(containsFiveBindingNitrogenWithoutCharge(valence(7, 0, 1, 1, 1)));
    assertFalse(containsFiveBindingNitrogenWithoutCharge(mol("C[N+](=O)[O-]")));
  }

  private static String matches(String target, String query, int marker) {
    StereoMolecule m = mol(target), q = mol(query);
    q.setFragment(true);
    q.setAtomColor(marker, COLOR_FOR_CENTER_SELECTION);
    StringBuilder out = new StringBuilder();
    for (int a = 0; a < m.getAtoms(); a++) out.append(atomAtomSubStrucMatch(m, a, q) ? 1 : 0);
    return out.toString();
  }

  @Test
  void markedQuery() {
    assertEquals(PIN ? "10" : "11", matches("CC", "CC", 0));
    assertEquals(PIN ? "01" : "11", matches("CC", "CC", 1));
    assertEquals(PIN ? "100" : "101", matches("CCC", "CCC", 0));
    assertEquals(PIN ? "100000" : "111111", matches("c1ccccc1", "c1ccccc1", 0));
  }

  @Test
  void directedQuery() {
    assertEquals("010", matches("CCC", "CCC", 1));
    assertEquals("010", matches("CCO", "CO", 0));
    assertEquals("001", matches("CCO", "CO", 1));
    assertEquals("000", matches("CCO", "CN", 1));
    assertEquals("101", matches("OCO", "CO", 1));
  }

  private static Set<Integer> dummies(StereoMolecule m, int root, int depth) {
    StereoMolecule f = getSphereWithDummyAtom(m, root, depth, 0);
    Set<Integer> at = new HashSet<>();
    for (int i = 0; i < f.getAtoms(); i++)
      if (f.getAtomicNo(i) == 0) {
        assertEquals(1, f.getConnAtoms(i));
        assertEquals(1, f.getConnBondOrder(i, 0));
        assertTrue(at.add(f.getAtomMapNo(f.getConnAtom(i, 0))));
      }
    return at;
  }

  @Test
  void dummyBoundary() {
    StereoMolecule m = mol("CCON");
    for (int i = 0; i < 4; i++) m.setAtomMapNo(i, i + 1, false);
    assertEquals(Set.of(PIN ? 4 : 2), dummies(m, 2, 2));
    assertEquals(Set.of(3), dummies(m, 1, 2));
    assertEquals(Set.of(), dummies(m, 1, 3));
    assertEquals(Set.of(1), dummies(graph(4, 7, 0), 0, 1));
  }

  @Test
  void sphereSelection() {
    int tests = 0;
    for (int n = 1; n <= 4; n++)
      for (int edges = 0; edges < (1 << (n * (n - 1) / 2)); edges++) {
        int[][] d = distances(n, edges, -1);
        StereoMolecule m = graph(n, edges, 0);
        for (int root = 0; root < n; root++)
          for (int depth = 1; depth <= n + 1; depth++) {
            tests++;
            boolean[] inside = new boolean[n];
            Set<Integer> expected = new HashSet<>();
            for (int i = 0; i < n; i++)
              if (d[root][i] < depth) {
                inside[i] = true;
                expected.add(i + 1);
              }
            assertArrayEquals(inside, getSphereAtomMask(m, root, depth));
            StereoMolecule f = getSphere(m, root, depth);
            assertTrue(f.isFragment());
            Set<Integer> observed = new HashSet<>();
            for (int a = 0; a < f.getAllAtoms(); a++) {
              int id = f.getAtomMapNo(a);
              observed.add(id);
              long q = f.getAtomQueryFeatures(a);
              assertTrue((q & cAtomQFNotAromatic) != 0);
              assertEquals(m.isRingAtom(id - 1), (q & cAtomQFNotChain) != 0);
            }
            assertEquals(expected, observed);
          }
      }
    assertEquals(1390, tests);
  }
}
