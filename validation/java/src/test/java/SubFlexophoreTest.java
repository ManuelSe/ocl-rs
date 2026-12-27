import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.*;
import static com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator.*;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.*;
import com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices;
import java.util.*;
import org.junit.jupiter.api.Test;

class SubFlexophoreTest {
  private static final boolean PIN = true;
  private static final int C = 390, N = 391, O = 392, S = 400;
  private static final int[] TYPES = {C, N, O, S};
  // Orthogonal edges of length 3, 4 and 12 angstrom from site 0.
  private static final int[][] XYZ = {{0, 0, 0}, {3, 0, 0}, {0, 4, 0}, {0, 0, 12}};
  private static final int[][] BINS = {
    {0, 6, 8, 24}, {6, 0, 10, 24}, {8, 10, 0, 25}, {24, 24, 25, 0}
  };

  private static byte[] peak(int bin) {
    var b = new byte[80];
    b[bin] = 100;
    return b;
  }

  private static PPNodeViz node(int code, int i) {
    var p = new PPNodeViz();
    p.add(code);
    p.addIndexOriginalAtom(i);
    p.setCoordinates(XYZ[i][0], XYZ[i][1], XYZ[i][2]);
    p.realize();
    return p;
  }

  private static MolDistHistViz sites(int... types) {
    var v = new MolDistHistViz(types.length);
    for (int i = 0; i < types.length; i++) v.addNode(node(types[i], i));
    for (int i = 0; i < types.length; i++)
      for (int j = i + 1; j < types.length; j++) v.setDistHist(i, j, peak(BINS[i][j]));
    v.realize();
    return v;
  }

  private static MolDistHist compact(int... types) {
    var m = new MolDistHist(types.length);
    for (int i = 0; i < types.length; i++) m.addNode(node(types[i], i));
    for (int i = 0; i < types.length; i++)
      for (int j = i + 1; j < types.length; j++) m.setDistHist(i, j, peak(BINS[i][j]));
    m.realize();
    return m;
  }

  private static int[] selected(int mask) {
    int[] sites = new int[Integer.bitCount(mask)];
    for (int i = 0, j = 0; i < 4; i++) if ((mask & (1 << i)) != 0) sites[j++] = i;
    return sites;
  }

  private static int mask(MolDistHistViz v) {
    int bits = 0;
    for (int i = 0; i < v.getNumPPNodes(); i++) {
      var p = v.getNode(i);
      int[] original = p.getArrayIndexOriginalAtoms();
      assertEquals(1, original.length);
      int index = original[0];
      assertEquals(0, bits & 1 << index);
      bits |= 1 << index;
      assertEquals(TYPES[index], p.getInteractionType(0));
      assertEquals(XYZ[index][0], p.getX());
      assertEquals(XYZ[index][1], p.getY());
      assertEquals(XYZ[index][2], p.getZ());
      for (int j = 0; j < i; j++) {
        int other = v.getNode(j).getArrayIndexOriginalAtoms()[0];
        assertArrayEquals(peak(BINS[index][other]), v.getDistHist(i, j));
      }
    }
    return bits;
  }

  @Test
  void visualSubsets() {
    var parent = sites(TYPES);
    for (int required = 0; required < 16; required++) {
      var v = parent.copy();
      for (int k : selected(required)) v.addMandatoryPharmacophorePoint(k);
      var expected = new TreeSet<Integer>();
      for (int mask = 1; mask < 16; mask++) if ((mask & required) == required) expected.add(mask);
      var actual = new TreeSet<Integer>();
      for (int k = 1; k <= 4; k++)
        for (var f : generateSubPharmacophores(v, k)) {
          assertEquals(k, f.getNumPPNodes());
          assertTrue(actual.add(mask(f)));
        }
      assertEquals(expected, actual);
      for (var list :
          List.of(
              generateSubPharmacophores(v, 1, 6),
              generateSubPharmacophores(List.of(v, v.copy()), 1, 4))) {
        var collected = new TreeSet<Integer>();
        for (var f : list) assertTrue(collected.add(mask(f)));
        assertEquals(expected, collected);
      }
    }
    assertEquals(15, mask(parent));
    assertNull(generateSubPharmacophores(parent, 5));
    assertTrue(generateSubPharmacophores(parent, 5, 6).isEmpty());
    assertTrue(generateSubPharmacophores(List.of(), 1, 3).isEmpty());
  }

  @Test
  void compactSubsets() {
    assertNotNull(new SubFlexophoreExtractorHelper());
    var m = compact(TYPES);
    for (int size = 1; size <= 4; size++) {
      var parts = generateSubPharmacophores(m, size);
      var actual = new HashSet<Integer>();
      for (var f : parts) {
        assertEquals(size, f.getNumPPNodes());
        int bits = 0;
        for (int i = 0; i < size; i++) {
          int type = f.getNode(i).getInteractionType(0);
          bits |= 1 << Arrays.binarySearch(TYPES, type);
        }
        assertEquals(size, Integer.bitCount(bits));
        assertTrue(actual.add(bits));
      }
      for (int bits = 1; bits < 16; bits++)
        assertEquals(size == Integer.bitCount(bits), actual.contains(bits));
    }
    assertNull(generateSubPharmacophores(m, 5));
    assertEquals(3, generateSubPharmacophores(compact(C, C, C), 2).size());
    for (int[] order : List.of(new int[] {3, 1, 0}, new int[] {0, 1, 3}, new int[] {2, 0})) {
      for (var f :
          List.of(
              getSubFragment(m, order), SubFlexophoreExtractorHelper.getSubFragment(m, order))) {
        for (int i = 0; i < order.length; i++) {
          assertEquals(TYPES[order[i]], f.getNode(i).getInteractionType(0));
          for (int j = 0; j < i; j++)
            assertArrayEquals(peak(BINS[order[i]][order[j]]), f.getDistHist(i, j));
        }
        f.setDistHist(0, 1, peak(79));
        assertArrayEquals(peak(BINS[order[0]][order[1]]), m.getDistHist(order[0], order[1]));
      }
    }
  }

  @Test
  void ranges() {
    var m = compact(C, C, O, S);
    for (int min : new int[] {0, 6, 7, 10, 11, 24, 25, 26})
      for (int max : new int[] {6, 9, 10, 24, 25, 79})
        if (max >= min)
          for (int distinct = 1; distinct <= 4; distinct++) {
            var generator = new SubFlexophoreGenerator(min, max, distinct);
            long near = 0, far = 0, uniform = 0;
            for (int size = 2; size <= 4; size++) {
              int hits = 0;
              for (int mask = 1; mask < 16; mask++) {
                if (Integer.bitCount(mask) != size) continue;
                int span = 0;
                for (int i : selected(mask))
                  for (int j : selected(mask)) span = Math.max(span, BINS[i][j]);
                int types = size - ((mask & 3) == 3 ? 1 : 0);
                if (span < min) near++;
                else if (span > max) far++;
                else if (types < distinct) uniform++;
                else hits++;
              }
              assertEquals(hits, generator.generateSubPharmacophoresCheckedRange(m, size).size());
            }
            var counts = generator.getViolatedConditionsCount();
            assertEquals(near, counts.getCcMissedMinRange());
            assertEquals(far, counts.getCcViolatedMaxRange());
            assertEquals(uniform, counts.getCcViolatedMinDiffInteractionTypes());
            var duplicate = new SubFlexophoreGenerator(generator);
            var fresh = duplicate.getViolatedConditionsCount();
            assertEquals(
                0,
                fresh.getCcMissedMinRange()
                    + fresh.getCcViolatedMaxRange()
                    + fresh.getCcViolatedMinDiffInteractionTypes());
            assertEquals(
                generator.generateSubPharmacophoresCheckedRange(m, 2).size(),
                duplicate.generateSubPharmacophoresCheckedRange(m, 2).size());
            var sum = new SubFlexophoreGenerator.ViolatedConditionsCount();
            sum.add(fresh);
            sum.add(fresh);
            assertEquals(2 * fresh.getCcMissedMinRange(), sum.getCcMissedMinRange());
            assertEquals(2 * fresh.getCcViolatedMaxRange(), sum.getCcViolatedMaxRange());
            assertEquals(
                2 * fresh.getCcViolatedMinDiffInteractionTypes(),
                sum.getCcViolatedMinDiffInteractionTypes());
          }
  }

  @Test
  void minorityConformer() {
    var m = compact(C, N);
    int[] pair = {0, 1};
    var g = new SubFlexophoreGenerator(24, 24, 2);
    var hist = new byte[80];
    hist[2] = 99;
    hist[24] = 1;
    m.setDistHist(0, 1, hist);
    assertArrayEquals(hist, g.getSubFragmentCheckedRange(m, pair).getDistHist(0, 1));
    hist[24] = 0;
    hist[25] = 1;
    m.setDistHist(0, 1, hist);
    assertNull(g.getSubFragmentCheckedRange(m, pair));
    assertEquals(1, g.getViolatedConditionsCount().getCcViolatedMaxRange());
    assertNull(g.generateSubPharmacophoresCheckedRange(m, 3));
    assertEquals(0, g.generateSubPharmacophoresCheckedRange(m, 1).size());
    assertEquals(2, g.getViolatedConditionsCount().getCcMissedMinRange());
  }

  @Test
  void orderedParent() {
    var p = sites(TYPES);
    var indices = new int[] {0, 2, 3};
    var f = getSubFragment(p, indices);
    assertArrayEquals(indices, f.getArrIndexParentNodes());
    assertEquals(13, mask(f));
    var copy = f.copy();
    assertNotSame(copy.getArrIndexParentNodes(), f.getArrIndexParentNodes());
    assertArrayEquals(indices, copy.getArrIndexParentNodes());
    copy.getNode(0).setX(50);
    assertEquals(0, f.getNode(0).getX());
    assertEquals(0, p.getNode(0).getX());
    assertNull(new MolDistHistVizFrag().getArrIndexParentNodes());
    assertNull(new MolDistHistVizFrag(2).getArrIndexParentNodes());
    var noIndices = new MolDistHistVizFrag(compact(C, N));
    noIndices.setArrIndexParentNodes(null);
    noIndices.swapNodes(0, 1);
    assertNull(noIndices.getArrIndexParentNodes());
  }

  @Test
  void reversedParent() {
    var p = sites(TYPES);
    int[] request = {3, 1, 0};
    var f = getSubFragment(p, request);
    assertEquals(11, mask(f));
    assertArrayEquals(new int[] {3, 1, 0}, request);
    assertArrayEquals(PIN ? request : new int[] {0, 1, 3}, f.getArrIndexParentNodes());
    assertEquals(PIN, request == f.getArrIndexParentNodes());
    assertEquals(C, f.getNode(0).getInteractionType(0));
    assertEquals(PIN ? S : C, p.getNode(f.getArrIndexParentNodes()[0]).getInteractionType(0));
    assertEquals(PIN ? 24 : 6, BINS[f.getArrIndexParentNodes()[0]][f.getArrIndexParentNodes()[1]]);
    assertArrayEquals(peak(6), f.getDistHist(0, 1));
  }

  @Test
  void repeatedType() {
    // A linear chain of four indistinguishable point types. Removing a point
    // changes the ordering of the remaining points by their distance profiles.
    var p = new MolDistHistViz(4);
    for (int i = 0; i < 4; i++) {
      var n = node(C, i);
      n.setCoordinates(i, 0, 0);
      p.addNode(n);
    }
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) p.setDistHist(i, j, peak(2 * (j - i)));
    p.realize();
    var req = new int[] {0, 1, 2};
    var f = getSubFragments(p, List.of(req)).get(0);
    assertArrayEquals(new int[] {0, 1, 2}, req);
    int wrong = 0;
    for (int i = 0; i < 3; i++) {
      int trueSite = f.getNode(i).getArrayIndexOriginalAtoms()[0];
      int parentSite = p.getNode(f.getArrIndexParentNodes()[i]).getArrayIndexOriginalAtoms()[0];
      if (trueSite != parentSite) wrong++;
    }
    assertEquals(PIN ? 2 : 0, wrong);
  }

  @Test
  void explicitSwap() {
    var p = sites(TYPES);
    var f = getSubFragment(p, new int[] {0, 1, 2});
    var c = new MolDistHistVizFrag(f);
    c.swapNodes(0, 2);
    assertEquals(O, c.getNode(0).getInteractionType(0));
    assertArrayEquals(PIN ? new int[] {0, 1, 2} : new int[] {2, 1, 0}, c.getArrIndexParentNodes());
    assertArrayEquals(new int[] {0, 1, 2}, f.getArrIndexParentNodes());
    c.canonize();
    assertArrayEquals(new int[] {0, 1, 2}, c.getArrIndexParentNodes());
  }

  private static MolDistHistViz hard() {
    var p = sites(ACCEPTOR_ID, DONOR_ID);
    p.setModeFlexophore(MODE_HARD_PPPOINTS);
    return p;
  }

  @Test
  void hardControl() {
    for (var m : List.of(hard(), hard().copy())) {
      assertTrue(m.isAcceptor(0));
      assertFalse(m.isAcceptor(1));
      assertTrue(m.isDonor(1));
      assertFalse(m.isDonor(0));
    }
    var f = getSubFragment(sites(C, O), new int[] {0, 1});
    assertEquals(MODE_SOFT_PPPOINTS, f.getNode(0).getModeFlexophore());
    assertFalse(f.isAcceptor(0));
    assertTrue(f.isAcceptor(1));
  }

  @Test
  void hardFragment() {
    var p = hard();
    for (var f :
        List.of(getSubFragment(p, new int[] {0, 1}), generateSubPharmacophores(p, 2).get(0))) {
      assertEquals(ACCEPTOR_ID, f.getNode(0).getInteractionType(0));
      assertEquals(DONOR_ID, f.getNode(1).getInteractionType(0));
      assertEquals(PIN ? MODE_SOFT_PPPOINTS : MODE_HARD_PPPOINTS, f.getNode(0).getModeFlexophore());
      assertEquals(!PIN, f.isAcceptor(0));
      if (PIN) assertThrows(NullPointerException.class, () -> f.isDonor(1));
      else assertTrue(f.isDonor(1));
    }
    assertTrue(p.isAcceptor(0));
    assertTrue(p.isDonor(1));
    // Formamide provides both sites and a backing molecule, so missing
    // coordinates cannot explain a lost acceptor in the subset.
    var mol = new Molecule3D();
    mol.addAtom(8);
    mol.addAtom(6);
    mol.addAtom(7);
    mol.addBond(0, 1, Molecule.cBondTypeDouble);
    mol.addBond(1, 2, Molecule.cBondTypeSingle);
    mol.setAtomX(1, 1.25);
    mol.setAtomX(2, 1.92);
    mol.setAtomY(2, 1.16);
    var parent = new MolDistHistViz(2, mol);
    parent.setModeFlexophore(MODE_HARD_PPPOINTS);
    parent.addNode(node(ACCEPTOR_ID, 0));
    var donor = node(DONOR_ID, 2);
    donor.setCoordinates(mol.getCoordinates(2));
    parent.addNode(donor);
    parent.setDistHist(0, 1, peak(4));
    parent.realize();
    var sub = getSubFragment(parent, new int[] {0, 1});
    assertNotSame(parent.getMolecule(), sub.getMolecule());
    assertEquals(!PIN, sub.isAcceptor(0));
    assertTrue(sub.isDonor(1));
    assertTrue(parent.isAcceptor(0));
  }

  @Test
  void hardMask() {
    var p = sites(ACCEPTOR_ID, DONOR_ID, CHARGE_NEG_ID, CHARGE_POS_ID);
    p.setModeFlexophore(MODE_HARD_PPPOINTS);
    for (int i = 0; i < 4; i++) {
      boolean[] chosen = new boolean[4];
      chosen[i] = true;
      var f = p.copy(chosen);
      int type = p.getNode(i).getInteractionType(0);
      assertEquals(type, f.getNode(0).getInteractionType(0));
      assertEquals(MODE_HARD_PPPOINTS, f.getNode(0).getModeFlexophore());
      assertEquals(!PIN && type == ACCEPTOR_ID, f.isAcceptor(0));
      assertEquals(!PIN && type == CHARGE_POS_ID, f.isChargePos(0));
      assertEquals(!PIN && type == CHARGE_NEG_ID, f.isChargeNeg(0));
      if (PIN) assertThrows(NullPointerException.class, () -> f.isDonor(0));
      else assertEquals(type == DONOR_ID, f.isDonor(0));
    }
  }

  @Test
  void helperPoints() {
    var mol = new Molecule3D();
    for (int i = 0; i < 4; i++) {
      mol.addAtom(TYPES[i] - 384);
      mol.setInteractionAtomType(i, TYPES[i]);
      mol.setAtomX(i, XYZ[i][0]);
      mol.setAtomY(i, XYZ[i][1]);
      mol.setAtomZ(i, XYZ[i][2]);
    }
    assertNotNull(new PPNodeVizHelper());
    int[] pair = {0, 1};
    var n = PPNodeVizHelper.createWithoutCoordinates(pair, 5, mol);
    assertEquals(5, n.getIndex());
    assertEquals(0, n.getX());
    assertEquals(0, n.getY());
    assertEquals(0, n.getZ());
    assertEquals(Set.of(0, 1), n.getIndexOriginalAtoms());
    var other = PPNodeVizHelper.createWithoutCoordinates(new MultCoordFragIndex(pair), 2, mol);
    assertEquals(2, other.getIndex());
    assertEquals(n, other);
    var list =
        PPNodeVizHelper.createWithoutCoordinates(
            List.of(new SubGraphIndices(pair), new SubGraphIndices(new int[] {2})), mol);
    assertEquals(2, list.size());
    assertEquals(O, list.get(1).getInteractionType(0));
    assertTrue(PPNodeVizHelper.equals(list, List.of(n, list.get(1))));
    assertFalse(PPNodeVizHelper.equals(list, List.of(n)));
    assertFalse(PPNodeVizHelper.equals(list, List.of(n, n)));
  }

  @Test
  void triangleCarriers() {
    var m = sites(TYPES);
    var t = new PPNodeVizTriangle(m.getNode(0), m.getNode(1), m.getNode(2));
    assertEquals(-1, t.getArea());
    assertSame(m.getNode(0), t.getNodeA());
    assertSame(m.getNode(1), t.getNodeB());
    assertSame(m.getNode(2), t.getNodeC());
    assertEquals(0, t.getCoordinatesA().x);
    assertEquals(3, t.getCoordinatesB().x);
    assertEquals(4, t.getCoordinatesC().y);
    t.setArea(6);
    var q = new PPNodeVizTriangle(t.getNodeA(), t.getNodeB(), m.getNode(3));
    q.setArea(18);
    assertTrue(t.compareTo(q) < 0);
    assertTrue(q.compareTo(t) > 0);
    assertTrue(PPNodeVizTriangle.getComparatorArea().compare(t, q) < 0);
    assertEquals(0, PPNodeVizTriangle.getComparatorArea().compare(t, t));
    assertTrue(t.toString().startsWith("area=6"));
    var indexed = new IndexCoordinates(2, 7, t.getCoordinatesC());
    assertSame(t.getCoordinatesC(), indexed.getCoord());
    var empty = new IndexCoordinates();
    empty.setIndex(indexed.getIndex());
    empty.setIndexOriginalAtom(indexed.getIndexOriginalAtom());
    empty.setCoord(indexed.getCoord());
    assertEquals(2, empty.getIndex());
    assertEquals(7, empty.getIndexOriginalAtom());
    assertEquals(4, empty.getCoord().y);
    assertTrue(empty.toString().contains("index orig=7"));
  }

  @Test
  void classCounts() {
    var v = sites(TYPES);
    var f = new MDHFeature(v, 9);
    var g = new MDHFeature(v);
    assertSame(v, f.getMdhvFeature());
    assertEquals(9, f.getIndex());
    assertEquals(Double.POSITIVE_INFINITY, f.getRatioClass1Class2());
    assertEquals(0, g.compareTo(f));
    f.increaseClass1(17);
    f.increaseClass1(3);
    f.increaseClass2(6);
    assertEquals("[3,17]", f.toStringListClass1());
    assertEquals("[6]", f.toStringListClass2());
    assertEquals(2, f.getRatioClass1Class2());
    assertTrue(f.compareTo(g) > 0);
    assertTrue(g.compareTo(f) < 0);
    assertTrue(f.toString().startsWith("9 risk\t2, no risk\t1, ratio\t2"));
  }

  @Test
  void duplicateHit() {
    var f = new MDHFeature(sites(C, O));
    f.increaseClass1(5);
    f.increaseClass2(9);
    var ex = assertThrows(RuntimeException.class, () -> f.increaseClass1(5));
    assertTrue(ex.getMessage().contains("already in active list"));
    assertEquals("[5]", f.toStringListClass1());
    assertEquals(PIN ? 2 : 1, f.getCounter1());
    assertEquals(PIN ? 2 : 1, f.getRatioClass1Class2());
    f.increaseClass1(6);
    assertEquals(PIN ? 3 : 2, f.getCounter1());
  }

  @Test
  void duplicateControlHit() {
    var f = new MDHFeature(sites(C, O));
    f.increaseClass1(5);
    f.increaseClass2(9);
    var ex = assertThrows(RuntimeException.class, () -> f.increaseClass2(9));
    assertTrue(ex.getMessage().contains("already in inactive list"));
    assertEquals("[9]", f.toStringListClass2());
    assertEquals(PIN ? 2 : 1, f.getCounter2());
    assertEquals(PIN ? 0.5 : 1, f.getRatioClass1Class2());
  }
}
