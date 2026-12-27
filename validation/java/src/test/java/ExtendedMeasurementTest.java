import static com.actelion.research.chem.ExtendedMoleculeFunctions.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.mcs.ListWithIntVec;
import java.util.*;
import org.junit.jupiter.api.Test;

class ExtendedMeasurementTest {
  private static StereoMolecule mol(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(139);
    StereoMolecule m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static int[][] connected(int n, int edges) {
    int[][] d = new int[n][n];
    int bit = 0;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) d[i][j] = d[j][i] = (edges & (1 << bit++)) != 0 ? 1 : n;
    for (int k = 0; k < n; k++)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) d[i][j] = Math.min(d[i][j], d[i][k] + d[k][j]);
    for (int distance : d[0]) if (distance == n) return null;
    return d;
  }

  private static int score(int[][] d, int a, int selection) {
    int total = 0;
    for (int i = 0; i < d.length; i++) if ((selection & (1 << i)) != 0) total += d[a][i] * d[a][i];
    return total;
  }

  private static List<Integer> extremes(int[][] d, int selection, int sign) {
    int best = Integer.MAX_VALUE;
    List<Integer> sites = new ArrayList<>();
    for (int i = 0; i < d.length; i++)
      if ((selection & (1 << i)) != 0) {
        int value = sign * score(d, i, selection);
        if (value < best) {
          best = value;
          sites.clear();
        }
        if (value == best) sites.add(i);
      }
    return sites;
  }

  @Test
  void quadraticRanks() {
    int graphs = 0;
    for (int n = 1; n <= 5; n++)
      for (int edges = 0; edges < (1 << (n * (n - 1) / 2)); edges++) {
        int[][] d = connected(n, edges);
        if (d == null) continue;
        graphs++;
        int all = (1 << n) - 1;
        assertEquals(extremes(d, all, 1), getTopologicalCenter(d));
        assertEquals(extremes(d, all, -1), getPeriphericPoints(d).stream().sorted().toList());
        int seen = 0;
        double last = -1;
        for (var entry : getAllIndicesSortedByDistance(d)) {
          assertEquals(0, seen & (1 << entry.getInt()));
          seen |= 1 << entry.getInt();
          assertEquals(score(d, entry.getInt(), all), entry.getDouble());
          assertTrue(entry.getDouble() >= last);
          last = entry.getDouble();
        }
        assertEquals(all, seen);
        for (int mask = 1; mask <= all; mask++) {
          ListWithIntVec subset = new ListWithIntVec(1);
          for (int i = n - 1; i >= 0; i--) if ((mask & (1 << i)) != 0) assertTrue(subset.addBit(i));
          subset.calculateHash();
          assertEquals(
              extremes(d, mask, 1), getTopologicalCenter(d, subset).stream().sorted().toList());
        }
      }
    assertEquals(772, graphs);
  }

  @Test
  void rectangularPairs() {
    int n = 6;
    int[][] path = new int[n][n];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) path[i][j] = Math.abs(i - j);
    for (int[] a : new int[][] {{0}, {5, 0}, {4, 3, 2}, {1, 1, 5, 0}})
      for (int[] b : new int[][] {{0, 1}, {5}, {0, 1, 2, 3, 4, 5}}) {
        int[] expected = new int[a.length * b.length];
        int k = 0;
        for (int i : a) for (int j : b) expected[k++] = Math.abs(i - j);
        assertArrayEquals(expected, getTopologicalDistances(path, a, b));
        Arrays.sort(expected);
        assertEquals(
            (expected[(k - 1) / 2] + expected[k / 2] + 1) / 2,
            getMedianTopologicalDistance(path, a, b));
      }
  }

  private static void check(Coordinates c, double x, double y, double z) {
    assertEquals(x, c.x, 1e-12);
    assertEquals(y, c.y, 1e-12);
    assertEquals(z, c.z, 1e-12);
  }

  @Test
  void cartesianGeometry() {
    StereoMolecule m = new StereoMolecule();
    m.addBond(m.addAtom(6), m.addAtom(8), cBondTypeSingle);
    m.addBond(1, m.addAtom(1), cBondTypeSingle);
    m.ensureHelperArrays(cHelperNeighbours);
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(3, 4, 0);
    m.getAtomCoordinates(2).set(3, 4, 12);
    assertEquals("0.00, 0.00, 0.00\n3.00, 4.00, 0.00\n3.00, 4.00, 12.00", toStringCoordinates(m));
    for (int move = 0; move < 2; move++) {
      double[][] d = getDistanceArray(m);
      assertEquals(3, d.length);
      assertArrayEquals(new double[] {0, 5, 13}, d[0]);
      assertArrayEquals(new double[] {5, 0, 12}, d[1]);
      assertArrayEquals(new double[] {13, 12, 0}, d[2]);
      double[][] heavy = getDistanceArrayNonHAts(m);
      assertEquals(2, heavy.length);
      assertArrayEquals(new double[] {0, 5}, heavy[0]);
      assertArrayEquals(new double[] {5, 0}, heavy[1]);
      check(getCenterGravity(m), 2 + move, 8.0 / 3 - 2 * move, 4 + 3 * move);
      check(getCenterGravity(m, new int[] {2, 0}), 1.5 + move, 2 - 2 * move, 6 + 3 * move);
      m.translate(1, -2, 3);
    }
    // setCoordinatesNull operates on getAtoms(), leaving ordinary explicit H in the tail.
    setCoordinatesNull(m);
    check(m.getAtomCoordinates(0), 0, 0, 0);
    check(m.getAtomCoordinates(1), 0, 0, 0);
    check(m.getAtomCoordinates(2), 5, 0, 18);
  }

  @Test
  void skeletonScopes() {
    StereoMolecule original = mol("NC(=O)C#N");
    StereoMolecule copy = getConverted2CarbonSkeleton(original);
    assertNotSame(original, copy);
    assertEquals(mol("CC(=C)C#C").getIDCode(), copy.getIDCode());
    assertEquals(2, replaceAtoms(original, 7, 6));
    assertEquals(mol("CC(=O)C#C").getIDCode(), original.getIDCode());
    createSkeleton(original);
    assertEquals(copy.getIDCode(), original.getIDCode());
    makeSkeleton(copy);
    assertEquals(mol("CC(C)CC").getIDCode(), copy.getIDCode());
    StereoMolecule a = mol("OCCO"), b = mol("OC");
    assertEquals(3, replaceAtoms(new ExtendedMolecule[] {a, b}, 8, 7));
    assertEquals(mol("NCCN").getIDCode(), a.getIDCode());
    assertEquals(mol("NC").getIDCode(), b.getIDCode());
    assertEquals(0, replaceAtoms(a, 8, 6));
  }

  @Test
  void hydrogenAndIsotopeCounts() {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    for (int mass : new int[] {0, 2, 3}) {
      int h = m.addAtom(1);
      m.setAtomMass(h, mass);
      m.addBond(0, h, cBondTypeSingle);
    }
    int[] atoms = getAtomCounts(m);
    assertEquals(1, atoms[6]);
    assertEquals(2, atoms[1]);
    assertEquals(1, atoms[151]);
    assertEquals(1, atoms[152]);
    assertEquals(5, Arrays.stream(atoms).sum());
    assertEquals(3, getDistanceArrayNonHAts(m).length);
    assertArrayEquals(atoms, getAtomCounts(getConverted2CarbonSkeleton(m)));
    assertEquals(6, getAtomCounts(mol("[13CH3]CO"))[1]);
  }

  @Test
  void aminoAcidCounts() {
    // Neutral C,H,N,O,S totals. The terminal OH supplies the oxygen missing from the residue.
    int[][] formula = {
      {3, 7, 1, 2, 0}, {6, 14, 4, 2, 0}, {4, 8, 2, 3, 0}, {4, 7, 1, 4, 0}, {3, 7, 1, 2, 1},
      {5, 10, 2, 3, 0}, {5, 9, 1, 4, 0}, {2, 5, 1, 2, 0}, {6, 9, 3, 2, 0}, {6, 13, 1, 2, 0},
      {6, 13, 1, 2, 0}, {6, 14, 2, 2, 0}, {5, 11, 1, 2, 1}, {9, 11, 1, 2, 0}, {5, 9, 1, 2, 0},
      {3, 7, 1, 3, 0}, {4, 9, 1, 3, 0}, {11, 12, 2, 2, 0}, {9, 11, 1, 3, 0}, {5, 11, 1, 2, 0}
    };
    int[] z = {6, 1, 7, 8, 16};
    for (int i = 0; i < 20; i++)
      for (int j = -1; j < 20; j++) {
        StereoMolecule m = new StereoMolecule();
        int residue = m.addAtom(171 + i);
        if (j >= 0) {
          int next = m.addAtom(171 + j);
          m.addBond(residue, next, cBondTypeSingle);
          residue = next;
        }
        m.addBond(residue, m.addAtom(8), cBondTypeSingle);
        int[] expected = new int[cMaxAtomicNo + 1];
        for (int k = 0; k < z.length; k++)
          expected[z[k]] = formula[i][k] + (j < 0 ? 0 : formula[j][k]);
        if (j >= 0) {
          expected[1] -= 2;
          expected[8]--;
        }
        assertArrayEquals(expected, getAtomCounts(m));
      }
  }

  @Test
  void acidAndBaseCounts() {
    for (String s : List.of("NCC(=O)O", "NC(C)C(O)=O")) {
      assertEquals(1, getNumAcidicOxygen(mol(s)));
      assertEquals(1, getNumBasicNitrogen(mol(s)));
    }
    assertEquals(2, getNumAcidicOxygen(mol("O=C(O)CC(O)=O")));
    assertEquals(0, getNumAcidicOxygen(mol("CC(=O)[O-]")));
    assertEquals(0, getNumBasicNitrogen(mol("CC(=O)N")));
    assertEquals(0, getNumBasicNitrogen(mol("[NH4+]")));
  }

  @Test
  void donorConvention() {
    // Broad structural flags here include ammonium and amide N as acceptors.
    for (String s : List.of("NC", "OC", "NC(=O)C", "[NH4+]", "[2H]N(C)C")) {
      StereoMolecule m = mol(s);
      int a = s.startsWith("[2H]") ? 1 : 0;
      assertTrue(isAcceptor(m, a));
      assertTrue(isDonor(m, a));
    }
    for (String s : List.of("N(C)(C)C", "O=CC", "O(C)C")) {
      StereoMolecule m = mol(s);
      assertTrue(isAcceptor(m, 0));
      assertFalse(isDonor(m, 0));
    }
    for (String s : List.of("CC", "SC", "FC")) {
      StereoMolecule m = mol(s);
      assertFalse(isAcceptor(m, 0));
      assertFalse(isDonor(m, 0));
    }
  }

  @Test
  void ringAndSize() {
    StereoMolecule aromatic = mol("Cc1ccncc1");
    int[] ring = extractAromaticRing(aromatic, new int[] {6, 5, 4, 3, 2, 1, 0}).clone();
    Arrays.sort(ring);
    assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, ring);
    assertNull(extractAromaticRing(aromatic, new int[] {0, 1, 2, 3, 4, 5}));
    assertNull(extractAromaticRing(mol("C1CCCCC1"), new int[] {0, 1, 2, 3, 4, 5}));
    var order = getComparatorAtomsBonds();
    assertTrue(order.compare(mol("C1CC1"), mol("CCCC")) < 0);
    assertTrue(order.compare(mol("C1CC1"), mol("CCC")) > 0);
    assertEquals(0, order.compare(mol("OCC"), mol("CCC")));
  }

  @Test
  void descriptorConvenience() {
    assertDoesNotThrow(ExtendedMoleculeFunctions::new);
    var h = DescriptorHandlerLongFFP512.getDefaultInstance();
    StereoMolecule a = mol("CCCC"), b = mol("CC(=O)O");
    assertEquals(1f, getSimilarity(a, mol("CCCC"), h));
    assertEquals(0f, getSimilarity(a, mol("c1ccccc1"), h));
    float score = getSimilarity(a, b, h);
    assertTrue(0 < score && score < 1);
    assertEquals(score, getSimilarity(b, a, h));
  }
}
