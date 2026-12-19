import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class HydrogenHelperTest {
  private static StereoMolecule chain(int... atoms) {
    var m = new StereoMolecule();
    for (int z : atoms) m.addAtom(z);
    for (int i = 1; i < atoms.length; i++) m.addBond(i - 1, i, cBondTypeSingle);
    return m;
  }

  private static void counts(StereoMolecule m, int atoms, int allAtoms, int bonds, int allBonds) {
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(atoms, m.getAtoms());
    assertEquals(allAtoms, m.getAllAtoms());
    assertEquals(bonds, m.getBonds());
    assertEquals(allBonds, m.getAllBonds());
  }

  @Test
  void hydrogenColdAndStaleCounts() {
    var m = chain(8, 1);
    // Characterization only. getAtoms and getBonds are undefined until neighbours are valid.
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    assertEquals(0, m.getAtoms());
    assertEquals(0, m.getBonds());
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    counts(m, 1, 2, 0, 1);
    m.setAtomMass(1, 2);
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    assertEquals(1, m.getAtoms());
    assertEquals(2, m.getAllAtoms());
    counts(m, 2, 2, 1, 1);
    assertEquals(1, m.getPlainHydrogens(0));
    assertEquals(2, m.getAllHydrogens(0));
    m.setAtomMass(1, 0);
    counts(m, 1, 2, 0, 1);
  }

  @Test
  void hydrogenHelperTransitions() {
    var m = chain(1, 6, 8);
    m.setAtomX(0, -1);
    m.setAtomX(2, 1);
    for (int level :
        new int[] {
          cHelperNeighbours,
          cHelperRingsSimple,
          cHelperRings,
          cHelperParities,
          cHelperCIP,
          cHelperSymmetrySimple
        }) {
      m.ensureHelperArrays(level);
      int expected = level == cHelperParities ? cHelperCIP : level;
      assertEquals(expected, m.getHelperArrayStatus());
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(expected, m.getHelperArrayStatus());
      assertArrayEquals(new int[] {0, 1, 2}, m.getHandleHydrogenMap());
    }
    m.setAtomMapNo(2, 11, true);
    assertEquals(cHelperSymmetrySimple, m.getHelperArrayStatus());
    m.setAtomMass(1, 13);
    assertEquals(cHelperRings, m.getHelperArrayStatus());
    m.setAtomMass(2, 3);
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    counts(m, 3, 3, 2, 2);
    assertEquals(3, m.getAtomMass(2));
    assertEquals(13, m.getAtomMass(1));
    assertEquals(11, m.getAtomMapNo(2));
    assertTrue(m.isAutoMappedAtom(2));
  }

  @Test
  void hydrogenLabelsAndCharges() {
    var m = chain(8, 1);
    counts(m, 1, 2, 0, 1);
    assertTrue(m.setAtomCustomLabel(1, "site-α"));
    assertFalse(m.isSimpleHydrogen(1));
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    counts(m, 2, 2, 1, 1);
    assertEquals("site-α", m.getAtomCustomLabel(1));
    assertFalse(m.setAtomCustomLabel(1, "site-α"));
    assertEquals(cHelperNeighbours, m.getHelperArrayStatus());
    m.setAtomCustomLabel(1, new byte[0]);
    assertNull(m.getAtomCustomLabel(1));
    counts(m, 1, 2, 0, 1);
    for (int q : new int[] {1, -1, 0}) {
      m.setAtomCharge(1, q);
      assertEquals(cHelperNone, m.getHelperArrayStatus());
      assertEquals(q == 0, m.isSimpleHydrogen(1));
      counts(m, q == 0 ? 1 : 2, 2, q == 0 ? 0 : 1, 1);
    }
  }

  @Test
  void hydrogenSpecialEnvironments() {
    // Atomic predicate alone is insufficient for suppressibility.
    for (var m : List.of(chain(1), chain(1, 1), chain(6, 1, 6), chain(1, 26))) {
      for (int i = 0; i < m.getAllAtoms(); i++)
        if (m.getAtomicNo(i) == 1) assertTrue(m.isSimpleHydrogen(i));
      counts(m, m.getAllAtoms(), m.getAllAtoms(), m.getAllBonds(), m.getAllBonds());
    }
    counts(chain(1, 13), 1, 2, 0, 1); // Al exception
    var doubleBond = chain(6, 1);
    doubleBond.setBondType(0, cBondTypeDouble);
    counts(doubleBond, 2, 2, 1, 1);
    var ligand = chain(26, 1);
    ligand.setBondType(0, cBondTypeMetalLigand);
    counts(ligand, 2, 2, 1, 1);
    assertEquals(1, ligand.getMetalBondedConnAtoms(0));
    assertEquals(0, ligand.getAllConnAtoms(0));
  }

  @Test
  void hydrogenMaskMutationAndBounds() {
    var m = chain(1, 6, 8, 1);
    boolean[] mask = {true, false, false, true};
    assertArrayEquals(new int[] {2, 1, 0, 3}, m.getHandleHydrogenAtomMap(mask));
    assertArrayEquals(new boolean[] {false, false, true, true}, mask);
    assertThrows(
        ArrayIndexOutOfBoundsException.class, () -> m.getHandleHydrogenAtomMap(new boolean[3]));
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    assertArrayEquals(new int[] {2, 1, 0, 3}, m.getHandleHydrogenMap());
    assertArrayEquals(new int[] {1, 0, 2}, m.getHandleHydrogenBondMap());
  }

  private static List<int[]> permutations(int n) {
    var result = new ArrayList<int[]>();
    if (n == 0) result.add(new int[0]);
    else
      for (int[] p : permutations(n - 1))
        for (int i = 0; i < n; i++) {
          int[] a = Arrays.copyOf(p, n);
          a[n - 1] = a[i];
          a[i] = n - 1;
          result.add(a);
        }
    return result;
  }

  @Test
  void hydrogenAllMethanolOrderings() {
    // Path vertices H-C-O-H and edges defined by consecutive vertex pairs.
    int[] z = {1, 6, 8, 1};
    int trials = 0;
    for (int[] vertices : permutations(4))
      for (int[] edges : permutations(3)) {
        int[] inserted = new int[4];
        var m = new StereoMolecule();
        for (int i = 0; i < 4; i++) {
          m.addAtom(z[vertices[i]]);
          inserted[vertices[i]] = i;
          m.setAtomX(i, vertices[i]);
          m.setAtomMapNo(i, 100 + vertices[i], vertices[i] == 0);
        }
        for (int i : edges) m.addBond(inserted[i], inserted[i + 1], cBondTypeSingle);
        int[] a = m.getHandleHydrogenMap(), b = m.getHandleHydrogenBondMap();
        assertArrayEquals(IntStream.range(0, 4).toArray(), Arrays.stream(a).sorted().toArray());
        assertArrayEquals(IntStream.range(0, 3).toArray(), Arrays.stream(b).sorted().toArray());
        counts(m, 2, 4, 1, 3);
        for (int i = 0; i < 4; i++) {
          int now = a[i];
          assertEquals(z[vertices[i]], m.getAtomicNo(now));
          assertEquals(vertices[i], m.getAtomX(now));
          assertEquals(100 + vertices[i], m.getAtomMapNo(now));
          assertEquals(vertices[i] == 0, m.isAutoMappedAtom(now));
          assertEquals(z[vertices[i]] == 1, now >= 2);
        }
        for (int i = 0; i < 3; i++) {
          int first = a[inserted[edges[i]]], second = a[inserted[edges[i] + 1]];
          assertEquals(first, m.getBondAtom(0, b[i]));
          assertEquals(second, m.getBondAtom(1, b[i]));
          assertEquals(b[i], m.getBond(first, second));
          assertEquals(edges[i] == 1, b[i] == 0);
        }
        int carbon = a[inserted[1]], oxygen = a[inserted[2]];
        assertEquals(2, m.getImplicitHydrogens(carbon));
        assertEquals(1, m.getExplicitHydrogens(carbon));
        assertEquals(3, m.getAllHydrogens(carbon));
        assertEquals(1, m.getAllHydrogens(oxygen));
        assertEquals(Runner.parse("CO").getIDCode(), m.getIDCode());
        trials++;
      }
    assertEquals(144, trials);
  }

  @Test
  void hydrogenFragmentProtection() {
    for (boolean protect : new boolean[] {true, false}) {
      var m = chain(1, 6, 1);
      m.setFragment(true);
      m.setHydrogenProtection(protect);
      counts(m, 1, protect ? 3 : 1, 0, protect ? 2 : 0);
      assertEquals(6, m.getAtomicNo(0));
      assertEquals(
          protect ? 0 : cAtomQFNot0Hydrogen | cAtomQFNot1Hydrogen,
          m.getAtomQueryFeatures(0) & cAtomQFHydrogen);
    }
  }

  @Test
  void hydrogenExplicitRemoval() {
    var m = chain(1, 8, 1);
    m.setAtomMass(2, 2);
    m.setAtomMapNo(0, 14, false);
    counts(m, 2, 3, 1, 2);
    assertEquals(1, m.getPlainHydrogens(1));
    assertEquals(2, m.getAllHydrogens(1));
    for (int pass = 0; pass < 2; pass++) {
      m.removeExplicitHydrogens(false);
      assertEquals(cHelperNone, m.getHelperArrayStatus());
      counts(m, 2, 2, 1, 1);
      assertEquals(1, m.getAtomicNo(0));
      assertEquals(2, m.getAtomMass(0));
      assertEquals(1, m.getImplicitHydrogens(1));
      assertEquals(2, m.getAllHydrogens(1));
      assertEquals(Runner.parse("[2H]O").getIDCode(), m.getIDCode());
    }
  }

  @Test
  void hydrogenParserModesAndStereo() {
    var parser =
        new SmilesParser(
            SmilesParser.MODE_NO_STACKTRACES | SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
    var m = parser.parseMolecule("[H:7]O[H:9]");
    counts(m, 1, 3, 0, 2);
    assertEquals(Set.of(7, 9), Set.of(m.getAtomMapNo(1), m.getAtomMapNo(2)));
    assertEquals(Runner.parse("O").getIDCode(), m.getIDCode());
    var stereo = parser.parseMolecule("C[C@H](O)F");
    String code = Runner.parse("C[C@H](O)F").getIDCode();
    assertEquals(1, stereo.getExplicitHydrogens(1));
    assertEquals(code, stereo.getIDCode());
    stereo.removeExplicitHydrogens(true);
    counts(stereo, 4, 4, 3, 3);
    assertEquals(code, stereo.getIDCode());
    assertNotEquals(Runner.parse("C[C@@H](O)F").getIDCode(), stereo.getIDCode());
  }
}
