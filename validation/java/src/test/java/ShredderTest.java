import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.shredder.MoleculeShredder.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.shredder.FragmentGenerator;
import com.actelion.research.chem.shredder.MoleculeShredder;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class ShredderTest {
  private static final boolean PIN = true;
  private static final int ALL_CUTS = cModeCutTerminalBondsAlso;
  private static final int SPHERE = ALL_CUTS | cModeOneSpereAroundCoreOnly;

  // A map number always identifies the same chemical position even when storage order changes.
  private static StereoMolecule path(int... order) {
    var m = new StereoMolecule();
    for (int i = 0; i < order.length; i++) m.addAtom(6);
    for (int i = 0; i < order.length; i++) {
      m.setAtomMapNo(order[i], i + 1, false);
      if (i != 0) m.addBond(order[i - 1], order[i], cBondTypeSingle);
    }
    return m;
  }

  private static StereoMolecule chain(int n) {
    return path(IntStream.range(0, n).toArray());
  }

  private static int mask(int[] indices) {
    int bits = 0;
    for (int i : indices) {
      assertEquals(0, bits & (1 << i));
      bits |= 1 << i;
    }
    return bits;
  }

  private static int members(StereoMolecule m) {
    return mask(IntStream.range(0, m.getAllAtoms()).map(i -> m.getAtomMapNo(i) - 1).toArray());
  }

  private static Set<Integer> masks(FragmentGenerator g) {
    var result = new HashSet<Integer>();
    for (BitSet bits : g.getFragments()) assertTrue(result.add(mask(bits.stream().toArray())));
    return result;
  }

  // Flood each nonempty vertex subset of a literal adjacency table.
  private static Set<Integer> connected(int[] adjacent, int min, int max) {
    var wanted = new HashSet<Integer>();
    for (int set = 1; set < (1 << adjacent.length); set++) {
      if (Integer.bitCount(set) < min || Integer.bitCount(set) > max) continue;
      int reached = Integer.lowestOneBit(set), previous;
      do {
        previous = reached;
        for (int v = 0; v < adjacent.length; v++)
          if ((previous & (1 << v)) != 0) reached |= set & adjacent[v];
      } while (reached != previous);
      if (reached == set) wanted.add(set);
    }
    return wanted;
  }

  @Test
  void connectedSets() {
    // Every labelled simple graph on five carbons, including K5 and disconnected inputs.
    for (int edges = 0; edges < 1024; edges++) {
      var m = new StereoMolecule();
      int[] adjacent = new int[5];
      int p = 0;
      for (int i = 0; i < 5; i++) {
        m.addAtom(6);
        for (int j = 0; j < i; j++) {
          if ((edges & (1 << p++)) != 0) {
            adjacent[i] |= 1 << j;
            adjacent[j] |= 1 << i;
            m.addBond(i, j, cBondTypeSingle);
          }
        }
      }
      assertEquals(
          connected(adjacent, 2, 5), masks(new FragmentGenerator(m, 2, 5)), "edges " + edges);
    }
    assertEquals(Set.of(7, 14, 28), masks(new FragmentGenerator(chain(5), 3, 3)));
    assertTrue(new FragmentGenerator(chain(3), 4, 6).getFragments().isEmpty());
    var m = chain(70);
    var pairs = new FragmentGenerator(m, 2, 2).getFragmentsAsIntArrays();
    assertEquals(69, pairs.size());
    for (int i = 0; i < 69; i++) assertArrayEquals(new int[] {i, i + 1}, pairs.get(i));
  }

  @Test
  void singletonAtoms() {
    var m = chain(3);
    m.addAtom(8);
    assertEquals(PIN ? Set.of() : Set.of(1), masks(new FragmentGenerator(chain(1), 1, 1)));
    for (int max : new int[] {1, 2, 3, 6}) {
      var g = new FragmentGenerator(m, 1, max);
      var expected = connected(new int[] {2, 5, 2, 0}, PIN ? 2 : 1, max);
      assertEquals(expected, masks(g));
      var mols = g.getFragmentsAsMolecules();
      assertEquals(expected.size(), mols.size());
      var atoms = new ArrayList<Integer>();
      for (var q : mols) if (q.getAllAtoms() == 1) atoms.add(q.getAtomicNo(0));
      Collections.sort(atoms);
      assertEquals(PIN ? List.of() : List.of(6, 6, 6, 8), atoms);
    }
    assertTrue(new FragmentGenerator(new StereoMolecule(), 1, 1).getFragments().isEmpty());
    assertTrue(new FragmentGenerator(m, 0, 0).getFragments().isEmpty());
  }

  @Test
  void recomputation() {
    for (var m : List.of(chain(5), path(0, 2, 4, 1, 3))) {
      var g = new FragmentGenerator(m, 2, 3);
      var first = List.copyOf(g.getFragments());
      assertEquals(7, new HashSet<>(first).size());
      for (int run = 2; run <= 4; run++) {
        g.computeFragments();
        var expected = new ArrayList<BitSet>();
        for (int r = 0; r < (PIN ? run : 1); r++) expected.addAll(first);
        assertEquals(expected, g.getFragments());
        assertEquals(expected.size(), g.getFragmentsAsBooleanArrays().size());
        assertEquals(expected.size(), g.getFragmentsAsIntArrays().size());
        assertEquals(expected.size(), g.getFragmentsAsMolecules().size());
      }
    }
  }

  @Test
  void inputIndices() {
    var left = chain(3);
    var right = chain(3);
    left.setAtomicNo(0, 8);
    right.setAtomicNo(2, 8);
    var a = new FragmentGenerator(left, 2, 2);
    var b = new FragmentGenerator(right, 2, 2);
    assertSame(left, a.getCanonizedInputMolecule());
    assertSame(right, b.getCanonizedInputMolecule());
    assertEquals(8, a.getCanonizedInputMolecule().getAtomicNo(0));
    assertEquals(6, b.getCanonizedInputMolecule().getAtomicNo(0));
    assertEquals(left.getIDCode(), right.getIDCode());
    assertEquals(8, a.getFragmentsAsMolecules().getFirst().getAtomicNo(0));
    assertEquals(6, b.getFragmentsAsMolecules().getFirst().getAtomicNo(0));

    for (int mass : new int[] {0, 2, 3}) {
      var methanol = chain(3);
      methanol.setAtomicNo(0, 1);
      methanol.setAtomMass(0, mass);
      methanol.setAtomicNo(1, 8);
      var g = new FragmentGenerator(methanol, 2, 2);
      assertEquals(mass == 0 ? 2 : 3, methanol.getAtoms());
      assertEquals(mass == 0 ? Set.of(3) : Set.of(3, 6), masks(g));
      assertEquals(
          mass == 0 ? 2 : 0,
          IntStream.range(0, 3)
              .filter(i -> methanol.getAtomicNo(i) == 1)
              .findFirst()
              .orElseThrow());
      assertEquals(mass == 0 ? 2 : 3, g.getFragmentsAsBooleanArrays().getFirst().length);
      if (mass != 0) assertEquals(mass, g.getFragmentsAsMolecules().getFirst().getAtomMass(0));
    }
  }

  @Test
  void projections() {
    // Carbon-13 methyl, nitrogen-15 ammonium and carboxylate in a zwitterion.
    var m = chain(4);
    m.setAtomMass(0, 13);
    m.setAtomicNo(1, 7);
    m.setAtomMass(1, 15);
    m.setAtomCharge(1, 1);
    m.setAtomicNo(3, 8);
    m.setAtomCharge(3, -1);
    m.addAtom(8);
    m.setAtomMapNo(4, 5, false);
    m.addBond(2, 4, cBondTypeDouble);
    var g = new FragmentGenerator(m, 2, 4);
    assertEquals(connected(new int[] {2, 5, 26, 4, 4}, 2, 4), masks(g));
    var indices = g.getFragmentsAsIntArrays();
    var flags = g.getFragmentsAsBooleanArrays();
    var mols = g.getFragmentsAsMolecules();
    for (int i = 0; i < mols.size(); i++) {
      var q = mols.get(i);
      var set = g.getFragments().get(i);
      assertArrayEquals(set.stream().toArray(), indices.get(i));
      assertEquals(5, flags.get(i).length);
      for (int j = 0; j < 5; j++) assertEquals(set.get(j), flags.get(i)[j]);
      assertEquals(mask(indices.get(i)), members(q));
      assertTrue(q.isFragment());
      assertEquals(set.cardinality() - 1, q.getBonds());
      for (int a = 0; a < q.getAtoms(); a++) {
        int site = q.getAtomMapNo(a) - 1;
        assertEquals(new int[] {6, 7, 6, 8, 8}[site], q.getAtomicNo(a));
        assertEquals(new int[] {13, 15, 0, 0, 0}[site], q.getAtomMass(a));
        assertEquals(new int[] {0, 1, 0, -1, 0}[site], q.getAtomCharge(a));
      }
      int doubles = 0;
      for (int b = 0; b < q.getBonds(); b++) if (q.getBondOrder(b) == 2) doubles++;
      assertEquals(set.get(4) ? 1 : 0, doubles);
    }
    indices.getFirst()[0] = 99;
    flags.getFirst()[0] = false;
    mols.getFirst().clear();
    assertEquals(0, g.getFragmentsAsIntArrays().getFirst()[0]);
    assertTrue(g.getFragmentsAsBooleanArrays().getFirst()[0]);
    assertEquals(2, g.getFragmentsAsMolecules().getFirst().getAtoms());
  }

  @Test
  void ringProjection() {
    var ring = chain(6);
    ring.addBond(5, 0, cBondTypeSingle);
    for (int i = 0; i < 6; i += 2) ring.setBondType(i, cBondTypeDouble);
    var g = new FragmentGenerator(ring, 2, 6);
    var counts = new int[7];
    for (var q : g.getFragmentsAsMolecules()) {
      int n = q.getAtoms();
      counts[n]++;
      assertEquals(n < 6, q.isFragment());
      assertEquals(n == 6 ? 6 : n - 1, q.getBonds());
      for (int b = 0; b < q.getBonds(); b++) {
        assertTrue(q.isDelocalizedBond(b));
        assertEquals(n == 6, q.isAromaticBond(b));
        if (n < 6) assertEquals(cBondTypeDelocalized, q.getBondType(b));
      }
    }
    assertArrayEquals(new int[] {0, 0, 6, 6, 6, 6, 1}, counts);
  }

  @Test
  void wedgeProjection() {
    // I above, Br to the left and Cl below run counterclockwise. The lowest
    // priority F toward the viewer inverts the reading to R.
    for (int wedge : new int[] {cBondTypeUp, cBondTypeDown}) {
      var m = new StereoMolecule();
      m.addAtom(0., 0.);
      for (int i = 0; i < 4; i++) {
        int a = m.addAtom((double) new int[] {1, 0, -1, 0}[i], (double) new int[] {0, 1, 0, -1}[i]);
        m.setAtomicNo(a, new int[] {9, 17, 35, 53}[i]);
        m.addBond(0, a, i == 0 ? wedge : cBondTypeSingle);
      }
      var g = new FragmentGenerator(m, 2, 5);
      int expected = wedge == cBondTypeUp ? cAtomCIPParityRorM : cAtomCIPParitySorP;
      assertEquals(expected, m.getAtomCIPParity(0));
      int pairs = 0, all = 0;
      for (var q : g.getFragmentsAsMolecules()) {
        if (q.getAtoms() == 2) {
          pairs++;
          assertEquals(cAtomCIPParityNone, q.getAtomCIPParity(0));
        }
        if (q.getAtoms() == 5) {
          all++;
          assertFalse(q.isFragment());
          assertEquals(expected, q.getAtomCIPParity(0));
          assertEquals(wedge, q.getBondType(0));
        }
      }
      assertEquals(4, pairs);
      assertEquals(1, all);
    }
  }

  private static Set<Integer> pieces(StereoMolecule m, int mode) {
    var d = new MoleculeShredder(m, mode);
    var got = new HashSet<Integer>();
    var dest = chain(3);
    for (int i = 0; i < d.getFragments(); i++) {
      var fresh = d.getFragment(null, i);
      assertTrue(fresh.isFragment());
      assertTrue(got.add(members(fresh)));
      assertSame(dest, d.getFragment(dest, i));
      assertEquals(members(fresh), members(dest));
    }
    return got;
  }

  @Test
  void cutModes() {
    assertEquals(Set.of(3, 12), pieces(chain(4), 0));
    assertEquals(Set.of(3, 4, 24, 7, 28), pieces(chain(5), 0));
    assertEquals(Set.of(3, 4, 24), pieces(chain(5), cModeCoreFragmentsOnly));
    assertEquals(Set.of(7, 28), pieces(chain(5), cModeExcludeCoreFragments));
    var ring = chain(4);
    ring.addBond(0, 3, cBondTypeSingle);
    assertTrue(pieces(ring, ALL_CUTS).isEmpty());
    ring.addAtom(8);
    ring.setAtomMapNo(4, 5, false);
    ring.addBond(0, 4, cBondTypeDouble);
    assertTrue(pieces(ring, 0).isEmpty());
    assertTrue(pieces(ring, ALL_CUTS).isEmpty());
    assertEquals(Set.of(15, 16), pieces(ring, cModeCutSpacersOffRings));
    var between = chain(7);
    between.addBond(2, 0, cBondTypeSingle);
    between.addBond(6, 4, cBondTypeSingle);
    assertEquals(Set.of(7, 8, 112, 15, 120), pieces(between, cModeCutSpacersOffRings));
    var spacer = chain(8);
    spacer.addBond(2, 0, cBondTypeSingle);
    spacer.addBond(7, 5, cBondTypeSingle);
    assertEquals(Set.of(7, 24, 224, 31, 248), pieces(spacer, cModeCutSpacersOffRings));
  }

  @Test
  void sphereControls() {
    // Along a path a one-sphere set spans at most three consecutive sites.
    var m = chain(5);
    assertEquals(Set.of(3, 6, 12, 24, 7, 14, 28), pieces(m, SPHERE | cModeExcludeCoreFragments));
    assertEquals(
        Set.of(3, 6, 12, 24, 7, 14, 28, 15, 30), pieces(m, ALL_CUTS | cModeExcludeCoreFragments));
    // Neopentane, with the centre first. Every proper connected set fits.
    var star = chain(1);
    for (int i = 1; i <= 4; i++) {
      star.addAtom(6);
      star.setAtomMapNo(i, i + 1, false);
      star.addBond(0, i, cBondTypeSingle);
    }
    var expected = connected(new int[] {30, 1, 1, 1, 1}, 1, 4);
    assertEquals(19, expected.size()); // four leaves, centre and 4 + 6 + 4 larger sets
    assertEquals(expected, pieces(star, SPHERE));
    assertEquals(expected, pieces(star, ALL_CUTS));
  }

  @Test
  void oneSphere() {
    var full = Set.of(1, 2, 4, 8, 3, 6, 12, 7, 14);
    // Physical positions stay fixed. A triple was missed when its centre had the highest index.
    int orders = 0;
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++)
        for (int c = 0; c < 4; c++)
          for (int d = 0; d < 4; d++) {
            if (IntStream.of(a, b, c, d).distinct().count() != 4) continue;
            orders++;
            var m = path(a, b, c, d);
            assertEquals(full, pieces(m, ALL_CUTS));
            var expected = new HashSet<>(full);
            if (PIN && b > Math.max(a, c)) expected.remove(7);
            if (PIN && c > Math.max(b, d)) expected.remove(14);
            assertEquals(expected, pieces(m, SPHERE));
          }
    assertEquals(24, orders);
    var star = chain(0);
    for (int i = 0; i < 5; i++) {
      star.addAtom(6);
      star.setAtomMapNo(i, i + 1, false);
    }
    for (int i = 0; i < 4; i++) star.addBond(4, i, cBondTypeSingle);
    var expected = PIN ? Set.of(17, 18, 20, 24) : connected(new int[] {16, 16, 16, 16, 15}, 2, 4);
    assertEquals(expected, pieces(star, SPHERE | cModeExcludeCoreFragments));
  }

  private static boolean matches(StereoMolecule query, String target) {
    var s = new SSSearcher();
    s.setMol(query, new SmilesParser().parseMolecule(target));
    return s.isFragmentInMolecule();
  }

  @Test
  void substitution() {
    var m = chain(4);
    m.setAtomicNo(2, 8); // ethyl methyl ether
    var q = new MoleculeShredder(m, cModeSetAtomQFNoMoreNeighbours).getFragment(null, 0);
    assertEquals(cAtomQFNoMoreNeighbours, q.getAtomQueryFeatures(0));
    assertEquals(cAtomQFMoreNeighbours, q.getAtomQueryFeatures(1));
    assertFalse(matches(q, "CC"));
    assertTrue(matches(q, "CCC"));
    assertTrue(matches(q, "CCO"));
    var exact =
        new MoleculeShredder(m, cModeSetAtomQFNoMoreNeighbours | cModeDiscardSubstitutionInfo)
            .getFragment(null, 0);
    assertTrue(matches(exact, "CC"));
    assertFalse(matches(exact, "CCC"));
    assertFalse(matches(exact, "CCO"));
    // Reverse the ether to exercise both directions of the severed C-O bond.
    for (int ether : new int[] {2, 1}) {
      var source = chain(4);
      source.setAtomicNo(ether, 8);
      var retain = new MoleculeShredder(source, cModeRetainSubstituentTypes);
      var ethyl = retain.getFragment(null, 2 - ether);
      var methoxy = retain.getFragment(null, ether - 1);
      assertEquals(3, ethyl.getAllAtoms());
      assertArrayEquals(new int[] {6}, ethyl.getAtomList(2));
      assertTrue(matches(ethyl, "CCO"));
      assertTrue(matches(ethyl, "CCCl"));
      assertFalse(matches(ethyl, "CCC"));
      assertFalse(matches(ethyl, "COC"));
      assertTrue(matches(methoxy, "COC"));
      assertFalse(matches(methoxy, "CCO"));
      assertFalse(matches(methoxy, "CON"));
    }
  }

  @Test
  void limitsAndColor() {
    assertEquals(35, new MoleculeShredder(chain(8), ALL_CUTS).getFragments());
    assertEquals(0, new MoleculeShredder(chain(9), ALL_CUTS).getFragments());
    var longChain = new MoleculeShredder(chain(64), ALL_CUTS | cModeCoreFragmentsOnly);
    assertEquals(64, longChain.getCoreFragments());
    assertEquals(64, longChain.getFragments());
    assertEquals(64, longChain.getFragment(null, 63).getAtomMapNo(0));
    assertEquals(
        0, new MoleculeShredder(chain(65), ALL_CUTS | cModeCoreFragmentsOnly).getFragments());
    var m = chain(4);
    m.setAtomColor(0, cAtomColorBlue);
    var plain = new MoleculeShredder(m, 0);
    assertEquals(cAtomColorBlue, plain.getFragment(null, 0).getAtomColor(0));
    assertEquals(cAtomColorBlue, m.getAtomColor(0));
    var color = new MoleculeShredder(m, cColorFragmentsInMolecule);
    for (int i : new int[] {0, 1, 0}) {
      color.getFragment(null, i);
      for (int j = 0; j < 4; j++)
        assertEquals(j / 2 == i ? cAtomColorDarkRed : cAtomColorNone, m.getAtomColor(j));
    }
  }
}
