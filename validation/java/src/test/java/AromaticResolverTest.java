import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class AromaticResolverTest {
  private static final boolean PIN = true;

  // Logical atom numbers and edge indices are independent of their insertion order.
  private static final class Drawing {
    final StereoMolecule mol = new StereoMolecule();
    final int[] atom, bond;
    final boolean[] mask;

    Drawing(int[] elements, int[][] edges, int seed, boolean typed) {
      var rng = new Random(seed);
      atom = new int[elements.length];
      bond = new int[edges.length];
      mask = typed ? null : new boolean[edges.length];
      for (int a : order(atom.length, rng)) atom[a] = mol.addAtom(elements[a]);
      for (int e : order(bond.length, rng)) {
        int side = rng.nextInt(2);
        boolean selected = edges[e].length == 2;
        bond[e] = mol.addBond(atom[edges[e][side]], atom[edges[e][1 - side]],
            typed && selected ? cBondTypeDelocalized : cBondTypeSingle);
        if (!typed) mask[bond[e]] = selected;
      }
    }

    int type(int e) {
      return mol.getBondType(bond[e]);
    }

    void resolved() {
      mol.ensureHelperArrays(cHelperRings);
      if (mask != null) assertArrayEquals(new boolean[mask.length], mask);
      for (int a : atom) assertEquals(cAtomRadicalStateNone, mol.getAtomRadical(a));
    }
  }

  private static List<Integer> order(int n, Random random) {
    var indices = new ArrayList<Integer>();
    for (int i = 0; i < n; i++) indices.add(i);
    Collections.shuffle(indices, random);
    return indices;
  }

  private static int[] carbons(int n) {
    int[] z = new int[n];
    Arrays.fill(z, 6);
    return z;
  }

  private static int[][] cycle(int n) {
    int[][] edges = new int[n][];
    for (int i = 0; i < n; i++) edges[i] = new int[] {i, (i + 1) % n};
    return edges;
  }

  @Test
  void chainsAndQueries() {
    for (int n = 2; n <= 12; n += 2) {
      int[][] path = Arrays.copyOf(cycle(n), n - 1);
      for (int seed = 0; seed < 12; seed++)
        for (boolean typed : new boolean[]{true, false})
          for (boolean fragment : new boolean[]{true, false}) {
            var d = new Drawing(carbons(n), path, seed, typed);
            d.mol.setFragment(fragment);
            boolean status = new AromaticityResolver(d.mol).locateDelocalizedDoubleBonds(d.mask);
            // An open query is retained rather than localized. Record the status separately.
            assertEquals(!fragment, status);
            d.resolved();
            assertEquals(fragment, d.mol.isFragment());
            for (int e = 0; e < n - 1; e++) {
              assertEquals(fragment ? cBondTypeDelocalized
                  : (e % 2 == 0 ? cBondTypeDouble : cBondTypeSingle), d.type(e));
              assertFalse(d.mol.isRingBond(d.bond[e]));
            }
            for (int i = 0; i < n; i++) {
              assertEquals(0, d.mol.getAtomCharge(d.atom[i]));
              if (!fragment)
                assertEquals(i == 0 || i == n - 1 ? 2 : 1, d.mol.getImplicitHydrogens(d.atom[i]));
            }
          }
    }
  }

  // Check the entire matching, without forcing an arbitrary resonance representative.
  private static void matching(Drawing d, int[][] edges, int donor) {
    int[] doubles = new int[d.atom.length];
    for (int i = 0; i < edges.length; i++) {
      assertTrue(d.mol.isAromaticBond(d.bond[i]));
      assertTrue(d.type(i) == cBondTypeDouble || d.type(i) == cBondTypeSingle);
      if (d.type(i) == cBondTypeDouble)
        for (int a : edges[i]) doubles[a]++;
    }
    for (int i = 0; i < doubles.length; i++) {
      assertEquals(i == donor ? 0 : 1, doubles[i]);
      assertEquals(0, d.mol.getAtomCharge(d.atom[i]));
    }
  }

  @Test
  void neutralRings() {
    int[][] fused = {{0,1}, {1,2}, {2,3}, {3,4}, {4,5}, {5,0},
                     {4,6}, {6,7}, {7,8}, {8,9}, {9,5}};
    for (int seed = 0; seed < 32; seed++)
      for (boolean typed : new boolean[]{true, false})
        for (int z : new int[]{6, 7, 8, 16, 0}) {
          int n = z == 0 ? 10 : z == 6 || z == 7 ? 6 : 5;
          int[][] edges = n == 10 ? fused : cycle(n);
          int[] elements = carbons(n);
          if (z != 0) elements[0] = z;
          var d = new Drawing(elements, edges, seed, typed);
          assertTrue(new AromaticityResolver(d.mol).locateDelocalizedDoubleBonds(d.mask));
          d.resolved();
          matching(d, edges, n == 5 ? 0 : -1);
          for (int a = 0; a < n; a++) {
            int h = elements[a] != 6 || n == 10 && (a == 4 || a == 5) ? 0 : 1;
            assertEquals(h, d.mol.getImplicitHydrogens(d.atom[a]));
          }
        }
  }

  @Test
  void donorChoice() {
    // Imidazole. The nitrogen flanked by longer bonds is singly bonded on both sides.
    int[][] edges = cycle(5);
    for (int seed = 0; seed < 24; seed++)
      for (int donor : new int[]{0, 2})
        for (boolean typed : new boolean[]{true, false}) {
          var d = new Drawing(new int[]{7, 6, 7, 6, 6}, edges, seed, typed);
          double[] lengths = new double[5];
          for (int e = 0; e < 5; e++)
            lengths[d.bond[e]] = (e == donor || (e + 1) % 5 == donor) ? 1.40 : 1.33;
          double[] original = lengths.clone();
          assertTrue(new AromaticityResolver(d.mol, lengths)
              .locateDelocalizedDoubleBonds(d.mask, false, false));
          assertArrayEquals(original, lengths);
          d.resolved();
          matching(d, edges, donor);
          assertEquals(1, d.mol.getImplicitHydrogens(d.atom[donor]));
          assertEquals(0, d.mol.getImplicitHydrogens(d.atom[2 - donor]));
        }
  }

  @Test
  void acetate() {
    int[][] edges = {{0,1,0}, {1,2}, {1,3}};
    for (int seed = 0; seed < 24; seed++)
      for (boolean typed : new boolean[]{true, false}) {
        var d = new Drawing(new int[]{6, 6, 8, 8}, edges, seed, typed);
        assertTrue(new AromaticityResolver(d.mol)
            .locateDelocalizedDoubleBonds(d.mask, true, false));
        d.resolved();
        assertEquals(cBondTypeSingle, d.type(0));
        assertEquals(0, d.mol.getAtomCharge(d.atom[0]));
        assertEquals(3, d.mol.getImplicitHydrogens(d.atom[0]));
        assertEquals(0, d.mol.getAtomCharge(d.atom[1]));
        assertEquals(0, d.mol.getImplicitHydrogens(d.atom[1]));
        int doubles = 0;
        for (int e = 1; e <= 2; e++) {
          int oxygen = d.atom[e + 1];
          assertEquals(0, d.mol.getImplicitHydrogens(oxygen));
          if (d.type(e) == cBondTypeDouble) {
            doubles++;
            assertEquals(0, d.mol.getAtomCharge(oxygen));
          } else {
            assertEquals(cBondTypeSingle, d.type(e));
            assertEquals(-1, d.mol.getAtomCharge(oxygen));
          }
        }
        assertEquals(1, doubles);
      }
  }

  @Test
  void pyridineOxide() {
    int[][] edges = Arrays.copyOf(cycle(6), 7);
    edges[6] = new int[]{0, 6, 0};
    for (int seed = 0; seed < 24; seed++)
      for (boolean typed : new boolean[]{true, false}) {
        var d = new Drawing(new int[]{7, 6, 6, 6, 6, 6, 8}, edges, seed, typed);
        assertTrue(new AromaticityResolver(d.mol)
            .locateDelocalizedDoubleBonds(d.mask, true, false));
        d.resolved();
        assertEquals(1, d.mol.getAtomCharge(d.atom[0]));
        assertEquals(-1, d.mol.getAtomCharge(d.atom[6]));
        assertEquals(cBondTypeSingle, d.type(6));
        assertEquals(0, d.mol.getImplicitHydrogens(d.atom[6]));
        for (int i = 0; i < 6; i++) {
          assertTrue(d.mol.isAromaticBond(d.bond[i]));
          assertNotEquals(d.type(i), d.type((i+1)%6));
        }
      }
  }

  @Test
  void nitro() {
    // Fix C and N positions in turn. The two remaining atom indices are interchangeable O.
    int cases = 0, wrong = 0;
    for (int c = 0; c < 4; c++)
      for (int n = 0; n < 4; n++) {
        if (c == n) continue;
        int[] oxygens = new int[2];
        for (int i = 0, j = 0; i < 4; i++) if (i != c && i != n) oxygens[j++] = i;
        for (int first : new int[]{0, 1})
          for (int carbonBond = 0; carbonBond < 3; carbonBond++)
            for (boolean typed : new boolean[]{true, false})
              for (boolean explicit : new boolean[]{true, false})
                for (int helpers : new int[]{0, cHelperNeighbours, cHelperRings, cHelperAll}) {
                  var m = new StereoMolecule();
                  for (int i = 0; i < 4; i++) m.addAtom(i == c ? 6 : i == n ? 7 : 8);
                  boolean[] mask = typed ? null : new boolean[3];
                  for (int i = 0, j = 0; i < 3; i++) {
                    int other = i == carbonBond ? c : oxygens[first ^ j++];
                    int type = typed && i != carbonBond ? cBondTypeDelocalized : cBondTypeSingle;
                    if (i % 2 == 0) m.addBond(n, other, type);
                    else m.addBond(other, n, type);
                    if (!typed) mask[i] = i != carbonBond;
                  }
                  if (explicit)
                    for (int i = 0; i < 3; i++) m.addBond(c, m.addAtom(1), cBondTypeSingle);
                  if (helpers != 0) m.ensureHelperArrays(helpers);
                  assertTrue(new AromaticityResolver(m)
                      .locateDelocalizedDoubleBonds(mask, true, explicit));
                  m.ensureHelperArrays(cHelperAll);
                  assertEquals(3, m.getAllHydrogens(c));
                  assertEquals(0, m.getAtomCharge(c));
                  assertEquals(1, m.getAtomCharge(n));
                  assertEquals(1, m.getBondOrder(carbonBond));
                  int doubles = 0, sum = 1;
                  for (int o : oxygens) {
                    assertEquals(0, m.getImplicitHydrogens(o));
                    int bond = m.getBond(n, o);
                    if (m.getBondOrder(bond) == 2) {
                      doubles++;
                      // The pin assigns a second negative charge when the double bond
                      // is visited first and the lower-index oxygen seeded the chain.
                      boolean extra = first == 1 && oxygens[0] < n;
                      assertEquals(PIN && extra ? -1 : 0, m.getAtomCharge(o));
                    } else {
                      assertEquals(1, m.getBondOrder(bond));
                      assertEquals(-1, m.getAtomCharge(o));
                    }
                    sum += m.getAtomCharge(o);
                  }
                  assertEquals(1, doubles);
                  if (sum != 0) wrong++;
                  cases++;
                }
      }
    assertEquals(1152, cases);
    assertEquals(PIN ? 384 : 0, wrong);
  }

  private static void rings(boolean reuse) {
    int[][] edges = Arrays.copyOf(cycle(6), 13);
    for (int i = 0; i < 6; i++) edges[6+i] = new int[]{6+i, 6+(i+1)%6};
    edges[12] = new int[]{0, 6, 0};
    for (int seed = 0; seed < 16; seed++)
      for (int helpers : new int[]{0, cHelperNeighbours, cHelperRings, cHelperCIP, cHelperAll})
        for (int first : new int[]{0, 6}) {
          var d = new Drawing(carbons(12), edges, seed, false);
          var r = new AromaticityResolver(d.mol);
          for (int start : new int[]{first, 6-first}) {
            if (!reuse) r = new AromaticityResolver(d.mol);
            if (helpers != 0) d.mol.ensureHelperArrays(helpers);
            boolean[] mask = new boolean[13];
            for (int e = start; e < start + 6; e++) mask[d.bond[e]] = true;
            boolean result = r.locateDelocalizedDoubleBonds(mask);
            assertArrayEquals(new boolean[13], mask);
            d.mol.ensureHelperArrays(cHelperRings);
            assertEquals(cBondTypeSingle, d.type(12));
            assertFalse(d.mol.isRingBond(d.bond[12]));
            for (int i = 0; i < 12; i++) {
              boolean done = start != first || i / 6 == start / 6;
              assertEquals(done, d.mol.isAromaticBond(d.bond[i]));
              if (done) {
                int next = i % 6 == 5 ? i - 5 : i + 1;
                assertTrue(d.type(i) == cBondTypeDouble || d.type(i) == cBondTypeSingle);
                assertNotEquals(d.type(i), d.type(next));
              } else assertEquals(cBondTypeSingle, d.type(i));
              assertEquals(0, d.mol.getAtomCharge(d.atom[i]));
              assertEquals(cAtomRadicalStateNone, d.mol.getAtomRadical(d.atom[i]));
            }
            assertEquals(!PIN || !reuse || start == first, result);
          }
        }
  }

  @Test
  void separateResolvers() {
    rings(false);
  }

  @Test
  void reusedResolver() {
    rings(true);
  }
}
