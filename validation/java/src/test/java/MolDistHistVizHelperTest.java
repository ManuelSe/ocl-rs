import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.descriptor.DescriptorWeightsHelper.*;
import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.*;
import static com.actelion.research.chem.descriptor.flexophore.MolDistHistVizHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.MultCoordFragIndex;
import java.util.*;
import org.junit.jupiter.api.Test;

class MolDistHistVizHelperTest {
  private static final boolean PIN = true;
  private static final int C = 390, N = 391, O = 392;

  private static PPNodeViz point(int type, int index, Coordinates xyz) {
    var p = new PPNodeViz();
    p.add(type);
    p.addIndexOriginalAtom(index);
    p.setCoordinates(xyz);
    p.realize();
    return p;
  }

  private static byte[] hist(int... values) {
    var b = new byte[80];
    for (int i = 0; i < values.length; i++) b[4 + i] = (byte) values[i];
    return b;
  }

  private static Molecule3D pair() {
    var m = new Molecule3D();
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, cBondTypeSingle);
    m.setCoordinates(0, new Coordinates(4, 2, 7));
    m.setCoordinates(1, new Coordinates(6, 2, 7));
    return m;
  }

  private static MolDistHistViz model(boolean backing, boolean hard) {
    var m = pair();
    var d = new MolDistHistViz(2, backing ? m : null);
    if (hard) d.setModeFlexophore(MODE_HARD_PPPOINTS);
    d.addNode(point(hard ? 0 : C, 0, m.getAtomCoordinates(0)));
    d.addNode(point(hard ? 1 : O, 1, m.getAtomCoordinates(1)));
    d.setDistHist(0, 1, hist(100));
    d.realize();
    return d;
  }

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertEquals(x, c.x);
    assertEquals(y, c.y);
    assertEquals(z, c.z);
  }

  private static PPNodeVizMultCoord multi(int type, int index, double x, double second) {
    var center = new Coordinates(x, 2, 7);
    var coords = new MultCoordFragIndex(new int[] {index});
    coords.addCoord(center);
    coords.addCoord(new Coordinates(second, 0, 0));
    return new PPNodeVizMultCoord(point(type, index, center), coords);
  }

  private static MolDistHistViz ensemble() {
    // 2 and 5 angstrom in the two conformers.
    return create(List.of(multi(O, 1, 6, 5), multi(C, 0, 4, 0)));
  }

  @Test
  void pairedConformers() {
    assertNotNull(new MolDistHistVizHelper());
    var v = ensemble();
    assertNull(v.getMolecule());
    assertEquals(2, v.getNumPPNodes());
    assertEquals(C, v.getNode(0).getInteractionType(0));
    assertEquals(O, v.getNode(1).getInteractionType(0));
    assertArrayEquals(hist(50, 0, 0, 0, 0, 0, 50), v.getDistHist(0, 1));
    xyz(getBarycenter(v), 5, 2, 7);
    var wrong = new MultCoordFragIndex(new int[] {0});
    wrong.addCoord(new Coordinates());
    var single = new PPNodeVizMultCoord(point(C, 0, new Coordinates()), wrong);
    assertThrows(RuntimeException.class, () -> create(List.of(single, multi(O, 1, 6, 5))));
  }

  @Test
  void centeredPair() {
    var d = model(true, false);
    var m = d.getMolecule();
    xyz(getBarycenter(d), 5, 2, 7);
    for (int k = 0; k < 2; k++) {
      centerNodes(d);
      xyz(getBarycenter(d), 0, 0, 0);
      for (int i = 0; i < 2; i++) {
        xyz(d.getNode(i).getCoordinates(), 2 * i - 1, 0, 0);
        xyz(m.getAtomCoordinates(i), 2 * i - 1, 0, 0);
      }
      assertArrayEquals(hist(100), d.getDistHist(1, 0));
    }
  }

  @Test
  void pointOnly() {
    var v = ensemble();
    if (PIN) assertThrows(NullPointerException.class, () -> centerNodes(v));
    else centerNodes(v);
    xyz(getBarycenter(v), 0, 0, 0);
    xyz(v.getNode(1).getCoordinates(), 1, 0, 0);
    assertArrayEquals(hist(50, 0, 0, 0, 0, 0, 50), v.getDistHist(0, 1));
  }

  @Test
  void emptyPoints() {
    var d = new MolDistHistViz(0, pair());
    assertTrue(Double.isNaN(getBarycenter(d).x));
    centerNodes(d);
    if (PIN) assertTrue(Double.isNaN(d.getMolecule().getAtomX(0)));
    else xyz(d.getMolecule().getAtomCoordinates(0), 4, 2, 7);
  }

  @Test
  void attachedCopy() {
    var m = pair();
    var d = model(false, false);
    d.set(m);
    centerNodes(d);
    xyz(getBarycenter(d), 0, 0, 0);
    if (PIN) xyz(d.getMolecule().getAtomCoordinates(0), 4, 2, 7);
    else xyz(d.getMolecule().getAtomCoordinates(0), -1, 0, 0);
    xyz(m.getAtomCoordinates(0), 4, 2, 7);
  }

  private static MolDistHistViz tetrahedron(int mass, int x, int y, int z) {
    var m = new Molecule3D();
    int[][] delta = {{0, 0, 0}, {1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, -1}};
    for (int i = 0; i < 5; i++) {
      m.addAtom(new int[] {6, 9, 17, 35, 1}[i]);
      m.setCoordinates(i, new Coordinates(x + delta[i][0], y + delta[i][1], z + delta[i][2]));
      if (i > 0) m.addBond(0, i, cBondTypeSingle);
    }
    m.setAtomMass(4, mass);
    var d = new MolDistHistViz(2, m);
    d.addNode(point(393, 1, m.getAtomCoordinates(1)));
    d.addNode(point(401, 2, m.getAtomCoordinates(2)));
    d.setDistHist(0, 1, hist(0, 100));
    d.realize();
    return d;
  }

  // Scalar triple product of F-C, Cl-C, H-C in the synthetic tetrahedron.
  private static double volume(Molecule3D m) {
    var c = m.getAtomCoordinates(0);
    var f = m.getAtomCoordinates(1).subC(c);
    var cl = m.getAtomCoordinates(2).subC(c);
    var h = m.getAtomCoordinates(4).subC(c);
    return (f.y * cl.z - f.z * cl.y) * h.x
        + (f.z * cl.x - f.x * cl.z) * h.y
        + (f.x * cl.y - f.y * cl.x) * h.z;
  }

  @Test
  void ordinaryHydrogen() {
    var d = tetrahedron(0, 4, 2, 7);
    var m = d.getMolecule();
    xyz(getBarycenter(d), 4, 3, 7);
    assertEquals(-4, volume(m));
    centerNodes(d);
    xyz(m.getAtomCoordinates(0), 0, -1, 0);
    if (PIN) xyz(m.getAtomCoordinates(4), 5, 1, 6);
    else xyz(m.getAtomCoordinates(4), 1, -2, -1);
    assertEquals(PIN ? 2 : -4, volume(m));
  }

  @Test
  void isotopeControl() {
    for (int mass : new int[] {2, 3})
      for (int x : new int[] {-13, 0, 5})
        for (int y : new int[] {-7, 2})
          for (int z : new int[] {-3, 7}) {
            var d = tetrahedron(mass, x, y, z);
            var m = d.getMolecule();
            centerNodes(d);
            assertEquals(-4, volume(m));
            xyz(m.getAtomCoordinates(4), 1, -2, -1);
            assertEquals(mass, m.getAtomMass(4));
            assertArrayEquals(hist(0, 100), d.getDistHist(0, 1));
          }
  }

  @Test
  void maxima() {
    var a = model(false, false);
    var b = model(false, false);
    a.setDistHist(0, 1, hist(60, 40));
    b.setDistHist(0, 1, hist(20, 40, 40));
    // Per-bin maxima 60,40,40 normalize to 43,29,29 with independent rounding.
    for (var inputs : List.of(List.of(a, b), List.of(b, a), List.of(a, b, a))) {
      var d = mergeDistHists(inputs);
      assertArrayEquals(hist(43, 29, 29), d.getDistHist(0, 1));
      assertArrayEquals(hist(60, 40), a.getDistHist(0, 1));
      assertArrayEquals(hist(20, 40, 40), b.getDistHist(0, 1));
    }
    assertNull(mergeDistHists(List.of()));
    var only = mergeDistHists(List.of(a));
    assertNotSame(a, only);
    assertNotSame(a.getNode(0), only.getNode(0));
    assertArrayEquals(hist(60, 40), only.getDistHist(0, 1));
    var incompatible = create(List.of(multi(N, 0, 4, 0), multi(O, 1, 6, 5)));
    var ex = assertThrows(RuntimeException.class, () -> mergeDistHists(List.of(a, incompatible)));
    assertTrue(ex.getMessage().contains("differ"));
  }

  @Test
  void moleculeMerge() {
    for (boolean hard : new boolean[] {false, true}) {
      var a = model(true, hard);
      var b = model(true, hard);
      b.setDistHist(0, 1, hist(0, 0, 100));
      if (PIN) {
        var ex = assertThrows(RuntimeException.class, () -> mergeDistHists(List.of(a, b)));
        assertTrue(ex.getMessage().contains("Largest atom index"));
      } else {
        var d = mergeDistHists(List.of(a, b));
        assertArrayEquals(hist(50, 0, 50), d.getDistHist(0, 1));
        assertNotSame(a.getMolecule(), d.getMolecule());
        assertEquals(2, d.getMolecule().getAtoms());
        assertArrayEquals(new int[] {1}, d.getNode(1).getArrayIndexOriginalAtoms());
        assertEquals(hard, d.isAcceptor(0));
        d.getMolecule().setAtomX(0, -30);
        xyz(a.getMolecule().getAtomCoordinates(0), 4, 2, 7);
      }
    }
  }

  @Test
  void pointOwnership() {
    var a = ensemble();
    var b = ensemble();
    var result = mergeDistHists(List.of(a, b));
    var p = assertInstanceOf(PPNodeVizMultCoord.class, result.getNode(0));
    assertEquals(PIN, p == a.getNode(0));
    p.setX(31);
    assertEquals(PIN ? 31 : 4, a.getNode(0).getX());
    assertEquals(4, b.getNode(0).getX());
    var q = assertInstanceOf(PPNodeVizMultCoord.class, result.getNode(1));
    assertArrayEquals(hist(50, 0, 0, 0, 0, 0, 50), create(List.of(p, q)).getDistHist(0, 1));
  }

  @Test
  void mergeMode() {
    var a = model(false, true);
    var b = model(false, true);
    var d = mergeDistHists(List.of(a, b));
    assertEquals(PIN ? MODE_SOFT_PPPOINTS : MODE_HARD_PPPOINTS, a.getNode(0).getModeFlexophore());
    assertEquals(MODE_HARD_PPPOINTS, b.getNode(0).getModeFlexophore());
    assertTrue(a.isAcceptor(0));
    assertEquals(!PIN, d.isAcceptor(0));
    if (!PIN) assertTrue(d.isDonor(1));
  }

  @Test
  void rejectingMerge() {
    var a = model(false, true);
    var b = model(false, false);
    assertThrows(RuntimeException.class, () -> mergeDistHists(List.of(a, b)));
    assertEquals(PIN ? MODE_SOFT_PPPOINTS : MODE_HARD_PPPOINTS, a.getNode(1).getModeFlexophore());
    assertTrue(a.isDonor(1));
  }

  // A C-O-N chain, optionally containing a separate, unbonded display site.
  private static MolDistHistViz categories(int slot, boolean group) {
    var m = new Molecule3D();
    int[] idx = new int[3];
    for (int atom = 0, k = 0; atom < (slot < 0 ? 3 : 4); atom++) {
      if (atom == slot) m.addAtom(6);
      else {
        idx[k] = m.addAtom(new int[] {6, 8, 7}[k]);
        k++;
      }
      m.setCoordinates(atom, new Coordinates(atom, 0, 0));
    }
    m.addBond(idx[0], idx[1], cBondTypeSingle);
    m.addBond(idx[1], idx[2], cBondTypeSingle);
    int n = group ? 2 : 3;
    var d = new MolDistHistViz(n, m);
    var carbon = point(C, idx[0], m.getAtomCoordinates(idx[0]));
    if (group) {
      carbon.addIndexOriginalAtom(idx[1]);
    } else d.addNode(point(O, idx[1], m.getAtomCoordinates(idx[1])));
    d.addNode(carbon);
    d.addNode(point(N, idx[2], m.getAtomCoordinates(idx[2])));
    for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) d.setDistHist(i, j, hist(100));
    d.realize();
    return d;
  }

  private static void expectWeight(MolDistHistViz d, int type, int label) {
    int i = 0;
    while (i < d.getNumPPNodes() && d.getNode(i).getInteractionType(0) != type) i++;
    assertTrue(i < d.getNumPPNodes());
    assertEquals(label == LABEL_WEIGHT_MANDATORY, d.isMandatoryPharmacophorePoint(i));
    assertEquals(new double[] {0.5, 1, 2}[label], d.getWeightPharmacophorePoint(i));
  }

  private static void exhaust(int slot) {
    for (int c = 0; c < 3; c++)
      for (int o = 0; o < 3; o++)
        for (int n = 0; n < 3; n++)
          for (boolean group : new boolean[] {false, true}) {
            int[] labels = {c, o, n};
            var d = categories(slot, group);
            if (PIN && slot >= 0 && slot < 3) {
              assertThrows(
                  ArrayIndexOutOfBoundsException.class, () -> setWeightsFromCategory(d, labels));
              continue;
            }
            setWeightsFromCategory(d, labels);
            int combined = c == 2 || o == 2 ? 2 : c == 0 || o == 0 ? 0 : 1;
            expectWeight(d, C, group ? combined : c);
            if (!group) expectWeight(d, O, o);
            expectWeight(d, N, n);
            assertArrayEquals(new int[] {c, o, n}, labels);
          }
  }

  @Test
  void weightControls() {
    exhaust(-1);
    exhaust(3);
    var d = categories(-1, false);
    assertThrows(RuntimeException.class, () -> setWeightsFromCategory(d, new int[] {0, 2}));
    expectWeight(d, C, 1);
    // Category updates can be applied over prior weights.
    setWeightsFromCategory(d, new int[] {2, 0, 1});
    setWeightsFromCategory(d, new int[] {0, 1, 1});
    assertTrue(d.isMandatoryPharmacophorePoint(0));
    assertEquals(0.5, d.getWeightPharmacophorePoint(0));
    expectWeight(d, O, 0);
  }

  @Test
  void displaySites() {
    for (int slot = 0; slot < 3; slot++) exhaust(slot);
  }

  @Test
  void shiftedWeight() {
    var m = pair();
    int dummy = m.addAtom(6);
    m.swapAtoms(0, dummy);
    var d = new MolDistHistViz(1, m);
    d.addNode(point(O, 1, m.getAtomCoordinates(1)));
    d.realize();
    // Remaining molecule order O, C. The O at original index 1 is compact index 0.
    setWeightsFromCategory(d, new int[] {2, 0});
    expectWeight(d, O, PIN ? 0 : 2);
    assertEquals(3, d.getMolecule().getAllAtoms());
    assertArrayEquals(new int[] {1}, d.getNode(0).getArrayIndexOriginalAtoms());
  }

  @Test
  void hydrogenOrdering() {
    // Attach unprepared H-C-O. Neighbour preparation moves O into position zero.
    var m = new Molecule3D();
    for (int z : new int[] {1, 6, 8}) m.addAtom(z);
    m.addBond(0, 1, cBondTypeSingle);
    m.addBond(1, 2, cBondTypeSingle);
    var d = new MolDistHistViz(1);
    d.addNode(point(O, 2, new Coordinates()));
    d.realize();
    d.set(m);
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> setWeightsFromCategory(d, new int[] {2, 0}));
    else {
      setWeightsFromCategory(d, new int[] {2, 0});
      expectWeight(d, O, 2);
    }
    assertEquals(1, d.getMolecule().getAtomicNo(0));
    assertEquals(8, d.getMolecule().getAtomicNo(2));
  }

  @Test
  void missingCategory() {
    var d = categories(3, false);
    d.getNode(2).addIndexOriginalAtom(3);
    int[] weights = {2, 2, 2};
    if (PIN)
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> setWeightsFromCategory(d, weights));
    else assertThrows(IllegalArgumentException.class, () -> setWeightsFromCategory(d, weights));
    expectWeight(d, C, PIN ? 2 : 1);
  }
}
