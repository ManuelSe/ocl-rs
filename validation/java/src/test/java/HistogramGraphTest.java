import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.*;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;

@SuppressWarnings("deprecation")
class HistogramGraphTest {
  private static final boolean PIN = true;
  // sp3 interaction types use 3 << 7 plus the element number.
  private static final int C = 390, N = 391, O = 392;

  private static byte[] bin(int index, int count) {
    byte[] a = new byte[80];
    a[index] = (byte) count;
    return a;
  }

  private static PPNodeViz point(int id) {
    var p = new PPNodeViz();
    p.add(id);
    p.realize();
    return p;
  }

  private static MolDistHistViz view(int... ids) {
    var v = new MolDistHistViz(ids.length);
    for (int i = 0; i < ids.length; i++) {
      var p = point(ids[i]);
      p.setCoordinates(i, i + 1, i + 2);
      assertEquals(i, v.addNode(p));
    }
    for (int i = 0; i < ids.length; i++)
      for (int j = i + 1; j < ids.length; j++)
        v.setDistHist(i, j, bin((ids[i] + ids[j]) % 80, 100));
    v.realize();
    return v;
  }

  private static MolDistHist compact() {
    var m = new MolDistHist(3);
    for (int id : new int[] {C, N, O}) m.addNode(PPNode.read("" + id));
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++) m.setDistHist(i, j, bin((2 * C + i + j) % 80, 100));
    m.realize();
    return m;
  }

  private static void edges(DistHist h) {
    assertEquals(3, h.getNumPPNodes());
    assertEquals(3, h.getBonds());
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++)
        assertArrayEquals(bin((2 * C + i + j) % 80, 100), h.getDistHist(j, i));
  }

  @Test
  void completeGraph() {
    MolDistHistViz.createIndexTables();
    for (int[] order :
        new int[][] {{C, N, O}, {C, O, N}, {N, C, O}, {N, O, C}, {O, C, N}, {O, N, C}}) {
      var v = view(order);
      var m = v.getMolDistHist();
      edges(v);
      edges(m);
      assertTrue(v.check());
      assertTrue(m.check());
      assertEquals(1, v.getNumCExclusiveNodes());
      assertEquals(2, v.getNumHeteroNodes());
      assertEquals(MODE_SOFT_PPPOINTS, m.getModeFlexophore());
      assertEquals(0, m.getNumMandatoryPharmacophorePoints());
      for (int i = 0; i < 3; i++) {
        assertEquals(C + i, v.getNode(i).getInteractionType(0));
        assertEquals(C + i, m.getNode(i).getInteractionType(0));
        assertEquals(i, v.getNode(i).getIndex());
        assertFalse(m.isMandatoryPharmacophorePoint(i));
        assertEquals(1, m.getWeightPharmacophorePoint(i));
        assertEquals(1, m.getPPPoints(i));
        int edge = 0;
        for (int j = 0; j < 3; j++)
          if (i != j) {
            assertEquals(j, v.getConnAtom(i, edge));
            assertEquals(j, m.getConnAtom(i, edge));
            int bond = v.getConnBond(i, edge++);
            assertEquals(Math.min(i, j), v.getBondAtom(0, bond));
            assertEquals(Math.max(i, j), v.getBondAtom(1, bond));
          }
      }
      assertEquals(compact(), m);
      assertEquals(12 + 3 * 5 + 3 * 80, m.getSizeBytes());
      assertTrue(m.containsFilledDistHist());
      assertFalse(m.containsTransUranium());
    }
  }

  @Test
  void compactText() {
    String nodes = "[(390*2,392) (391) (392)]";
    String text =
        nodes
            + Arrays.toString(bin(0, 100))
            + Arrays.toString(bin(3, 100))
            + Arrays.toString(bin(79, 100));
    var m = MolDistHist.read(text);
    assertEquals(text, m.toString());
    assertEquals(nodes, m.toStringNodes());
    assertEquals(text.substring(nodes.length()), m.toStringHists());
    assertEquals("(390*2,392)\n(391)\n(392)", m.toStringNodesLineWise());
    assertEquals(2, m.getPPPoints(0));
    assertEquals(2, m.getNode(0).getInteractionTypeCount());
    assertArrayEquals(bin(0, 100), m.getDistHist(0, 1));
    assertArrayEquals(bin(3, 100), m.getDistHist(0, 2));
    assertArrayEquals(bin(79, 100), m.getDistHist(1, 2));
    assertEquals(3, MolDistHist.readNodes(text).size());
    var just = MolDistHist.readNodes2MDH(nodes);
    assertTrue(m.equalNodes(just));
    assertNotEquals(m, just);
    assertFalse(just.containsFilledDistHist());
    assertEquals("[(390:C.3-0-) (391:N.3-0-) (392:O.3-0-)]", compact().toStringNodesElusive());
    assertEquals(
        "(390:C.3-0-)\n(391:N.3-0-)\n(392:O.3-0-)", compact().toStringNodesElusiveLineWise());
    assertEquals("[(390)]", MolDistHist.read("[(390)]").toString());
    assertThrows(RuntimeException.class, () -> MolDistHist.read("[(390) (392)][1]"));
    assertEquals("[()]", new MolDistHist().toString());
    assertTrue(MolDistHist.readNodes2MDH("[(390) (93)]").containsTransUranium());
  }

  @Test
  void visualizationText() {
    var v = view(N, C, O);
    assertEquals("[(390) (391) (392)]", v.toStringNodesShort());
    assertEquals("[(C.3-0-) (N.3-0-) (O.3-0-)]", v.toStringPPNodesText());
    assertEquals(compact().toStringNodesElusive(), v.toStringPPNodesElusive());
    assertTrue(v.toString().startsWith(v.toStringNodesText()));
    assertTrue(v.toStringShort().startsWith("[(390) (391) (392)][["));
    String normal = v.toStringShortWithWeights();
    v.setNodeWeight(1, 2);
    assertNotEquals(normal, v.toStringShortWithWeights());
    assertTrue(v.toStringShortWithWeights().contains("(391)"));
    v.resetNodeWeights();
    assertEquals(normal, v.toStringShortWithWeights());
  }

  @Test
  void ordinaryCopies() {
    var m = compact();
    m.setIdentifier(517);
    var v = new MolDistHistViz(m);
    var w = new MolDistHistViz();
    v.setNodeWeight(1, 2.5);
    v.addMandatoryPharmacophorePoint(1);
    v.setMark(2, true);
    v.copy(w);
    for (var dst : List.of(new MolDistHist(m), m.copy())) {
      edges(dst);
      assertEquals(517, dst.getIdentifier());
      dst.setDistHist(0, 1, bin(9, 50));
      assertNotEquals(m, dst);
      assertTrue(m.equalNodes(dst));
      edges(m);
    }
    for (var dst : List.of(w, new MolDistHistViz(v), v.copy())) {
      edges(dst);
      assertEquals(517, dst.getIdentifier());
      assertEquals(v, dst);
      assertEquals(2.5, dst.getWeightPharmacophorePoint(1));
      assertTrue(dst.isMandatoryPharmacophorePoint(1));
      assertTrue(dst.isMarked(2));
      dst.removeInevitablePharmacophorePoint(1);
      dst.setMarkAll(false);
      dst.getNode(0).setCoordinates(9, 8, 7);
      assertEquals(-1, v.getIndexFromCoord(9, 8, 7));
      assertTrue(v.isMandatoryPharmacophorePoint(1));
      assertTrue(v.isMarked(2));
      assertEquals(v, dst);
    }
  }

  @Test
  void selfCopy() {
    var m = compact();
    var v = view(C, N, O);
    v.addMandatoryPharmacophorePoint(1);
    v.setNodeWeight(2, 2.5);
    m.copy(m);
    v.copy(v);
    edges(m);
    edges(v);
    assertEquals(PIN ? "[() () ()]" : "[(390) (391) (392)]", m.toStringNodes());
    assertEquals(PIN ? 0 : 3, v.getNodes().size());
    assertEquals(PIN ? 0 : 1, v.getNumMandatoryPharmacophorePoints());
    assertEquals(PIN ? 0 : 2.5, v.getWeightPharmacophorePoint(2));
  }

  private static int[][] atoms() {
    return new int[][] {{1}, {0, 3}, {2}};
  }

  @Test
  void atomCodec() {
    var m = compact();
    m.setNodeAtoms(atoms());
    var codec = new MolDistHistEncoder();
    String encoded = codec.encode(m);
    for (var d :
        List.of(
            codec.decode(encoded),
            codec.decode(encoded.getBytes(java.nio.charset.StandardCharsets.UTF_8)))) {
      assertArrayEquals(atoms(), d.getNodeAtoms());
      edges(d);
      assertEquals(m, d);
    }
  }

  @Test
  void copyAtoms() {
    var m = compact();
    m.setNodeAtoms(atoms());
    var into = compact();
    int[][] old = {{2}, {1}, {0}};
    into.setNodeAtoms(old);
    m.copy(into);
    if (PIN) assertSame(old, into.getNodeAtoms());
    else assertArrayEquals(atoms(), into.getNodeAtoms());
    for (var d : List.of(new MolDistHist(m), m.copy())) {
      if (PIN) assertNull(d.getNodeAtoms());
      else {
        assertArrayEquals(atoms(), d.getNodeAtoms());
        assertNotSame(m.getNodeAtoms(), d.getNodeAtoms());
        d.getNodeAtoms()[1][1] = 5;
        assertArrayEquals(atoms(), m.getNodeAtoms());
      }
    }
    compact().copy(into);
    if (PIN) assertSame(old, into.getNodeAtoms());
    else assertNull(into.getNodeAtoms());
  }

  private static MolDistHistViz hard(int code) {
    var v = view(code);
    v.setModeFlexophore(MODE_HARD_PPPOINTS);
    return v;
  }

  @Test
  void hardLabels() {
    for (int i = 0; i <= 7; i++) {
      var v = hard(i);
      assertEquals(i == ACCEPTOR_ID, v.isAcceptor(0));
      assertEquals(i == DONOR_ID, v.isDonor(0));
      assertEquals(i == CHARGE_POS_ID, v.isChargePos(0));
      assertEquals(i == CHARGE_NEG_ID, v.isChargeNeg(0));
      assertEquals(i == AROM_RING_ID, v.isAromatic(0));
      assertEquals(MODE_HARD_PPPOINTS, v.getNode(0).getModeFlexophore());
    }
    assertTrue(hard(LIPO_ID).isAliphatic(0));
    var soft = view(C, N, O);
    for (int i = 0; i < 3; i++) {
      assertEquals(i == 0, soft.isOnlyCarbon(i));
      assertEquals(i == 0, soft.isAliphatic(i));
      assertEquals(i != 0, soft.isAcceptor(i));
    }
  }

  @Test
  void nonLipoLabels() {
    for (int id :
        new int[] {
          ACCEPTOR_ID, DONOR_ID, CHARGE_NEG_ID, CHARGE_POS_ID, AROM_RING_ID, EXIT_VECTOR_ID
        }) {
      var v = hard(id);
      assertEquals(PIN, v.isAliphatic(0));
      assertEquals(PIN, new MolDistHistViz(v).isAliphatic(0));
    }
  }

  @Test
  void pointMetadata() {
    var v = view(N, O, C);
    assertEquals(0, v.getNumMandatoryPharmacophorePoints());
    v.addMandatoryPharmacophorePoint(2);
    v.addMandatoryPharmacophorePoint(2);
    assertEquals(List.of(2), v.getInevitablePharmacophorePoints());
    assertTrue(v.toStringInevitable().contains("Num inevitable 1"));
    v.removeInevitablePharmacophorePoint(2);
    assertFalse(v.isMandatoryPharmacophorePoint(2));
    v.addMandatoryPharmacophorePoint(1);
    v.resetInevitablePharmacophorePoints();
    assertEquals(0, v.getNumMandatoryPharmacophorePoints());
    v.setMarkAll(true);
    v.setMark(1, false);
    v.setMappingIndex(1, 8);
    v.setSimilarityMappingNodes(1, .75f);
    assertTrue(v.isMarked(0));
    assertFalse(v.isMarked(1));
    assertEquals(.75f, v.getNode(1).getSimilarityMappingNodes());
    assertEquals(8, v.getInfo(1));
    v.resetInfoColor();
    assertEquals(-1, v.getInfo(1));
    assertEquals(0, v.getIndexFromCoord(2, 3, 4));
    assertEquals(-1, v.getIndexFromCoord(2, 3, 5));
    v.setNodeWeight(2, 2.5);
    v.swapNodes(0, 2);
    assertEquals(2.5, v.getWeightPharmacophorePoint(0));
    assertEquals(O, v.getNode(0).getInteractionType(0));
    v.createNodeIndex();
    assertEquals(0, v.getNode(0).getIndex());
    v.canonize();
    edges(v);
    assertEquals(2.5, v.getWeightPharmacophorePoint(2));
  }

  // Distance matrices in the same point order as the graph, from two scalene triangles.
  private static void tablePermutation() {
    double[][] first = {{0, 3, 4}, {3, 0, 5}, {4, 5, 0}},
        second = {{0, 4, 5}, {4, 0, 6}, {5, 6, 0}};
    var tables = List.of(first, second);
    for (int[] order :
        new int[][] {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}) {
      var v = new MolDistHistViz(3);
      for (int id : order) v.addNode(point(C + id));
      var inputs = new ArrayList<double[][]>();
      for (var table : tables) {
        double[][] permuted = new double[3][3];
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) permuted[i][j] = table[order[i]][order[j]];
        inputs.add(permuted);
      }
      v.setDistanceTables(inputs);
      v.realize();
      for (int k = 0; k < 2; k++)
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            assertEquals(C + i, v.getNode(i).getInteractionType(0));
            assertEquals((PIN ? inputs : tables).get(k)[i][j], v.getDistanceTables().get(k)[i][j]);
          }
    }
  }

  @Test
  void mandatoryMoves() {
    tablePermutation();
    for (int mask = 0; mask < 8; mask++)
      for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) {
          var v = view(C, N, O);
          for (int i = 0; i < 3; i++)
            if ((mask & (1 << i)) != 0) v.addMandatoryPharmacophorePoint(i);
          v.swapNodes(a, b);
          assertEquals(Integer.bitCount(mask), v.getNumMandatoryPharmacophorePoints());
          for (int i = 0; i < 3; i++) {
            int original = i == a ? b : i == b ? a : i;
            assertEquals(C + original, v.getNode(i).getInteractionType(0));
            assertEquals(
                (mask & (1 << (PIN ? i : original))) != 0, v.isMandatoryPharmacophorePoint(i));
          }
          v.canonize();
          edges(v);
          for (int i = 0; i < 3; i++)
            assertEquals((mask & (1 << i)) != 0, v.isMandatoryPharmacophorePoint(i));
        }
    var v = new MolDistHistViz(2);
    v.addNode(point(O));
    v.addNode(point(C));
    v.addMandatoryPharmacophorePoint(0);
    v.realize();
    assertEquals(O, v.getNode(1).getInteractionType(0));
    assertEquals(!PIN, v.isMandatoryPharmacophorePoint(1));
  }

  @Test
  void distinctKeys() {
    var m = compact();
    var v = view(C, N, O);
    assertNotEquals(m, v);
    assertNotEquals(v, m);
    assertNotEquals(m, "text");
    assertNotEquals(m, new MolDistHist(1));
    assertNotEquals(v, view(C, N));
    var d = m.copy();
    d.setDistHist(1, 2, bin(0, 100));
    assertTrue(m.equalNodes(d));
    assertNotEquals(m, d);
    assertNotEquals(v, new MolDistHistViz(d));
    assertFalse(m.equalNodes(MolDistHist.readNodes2MDH("[(390) (391) (393)]")));
    assertEquals(m.hashCode(), m.copy().hashCode());
    assertEquals(v.hashCode(), v.copy().hashCode());
  }

  private static void compareKeys(Object a, Object b) {
    assertEquals(a, b);
    assertEquals(b, a);
    var set = new HashSet<>();
    set.add(a);
    set.add(b);
    assertEquals(PIN ? 2 : 1, set.size());
    assertEquals(!PIN, a.hashCode() == b.hashCode());
    if (PIN) assertThrows(NullPointerException.class, () -> a.equals(null));
    else assertFalse(a.equals(null));
  }

  @Test
  void aggregateKeys() {
    var m = MolDistHist.readNodes2MDH("[(390)]");
    var d = MolDistHist.readNodes2MDH("[(390*2)]");
    compareKeys(m, d);
    var v = view(C, N, O);
    var w = v.copy();
    w.setMappingIndex(1, 7);
    w.getNode(1).setCoordinates(1, 8, 9);
    compareKeys(v, w);
    assertTrue(m.equalNodes(d));
    if (PIN) assertThrows(NullPointerException.class, () -> m.equalNodes(null));
    else assertFalse(m.equalNodes(null));
  }

  @Test
  void mergeCompatible() {
    var m = compact();
    var v = view(O, N, C);
    v.setDistHist(1, 2, bin(0, 100));
    MolDistHistViz.merge(v, m);
    edges(v);
    edges(m);
    v.setDistHist(0, 1, bin(0, 100));
    edges(m);
    var err = assertThrows(RuntimeException.class, () -> MolDistHistViz.merge(view(O), m));
    assertEquals("Size differs.", err.getMessage());
  }

  @Test
  void mismatchDiagnostic() {
    for (int i = 0; i < 3; i++) {
      var m = new MolDistHist(3);
      var v = view(C, N, O);
      for (int j = 0; j < 3; j++) m.addNode(PPNode.read("" + (i == j ? 393 : C + j)));
      m.realize();
      var err = assertThrows(RuntimeException.class, () -> MolDistHistViz.merge(v, m));
      if (PIN && i > 0) assertInstanceOf(ArrayIndexOutOfBoundsException.class, err);
      else assertTrue(err.getMessage().startsWith("Node " + i + " differs."));
      edges(v);
      assertFalse(m.containsFilledDistHist());
    }
  }

  @Test
  void explicitWeightReset() {
    var v = view(C, O);
    v.setNodeWeight(0, .5);
    v.realize();
    assertEquals(1, v.getWeightPharmacophorePoint(0));
    var pending = new MolDistHistViz(2);
    pending.addNode(point(O));
    pending.addNode(point(C));
    assertThrows(RuntimeException.class, () -> pending.setNodeWeight(0, 2));
    assertThrows(RuntimeException.class, pending::resetNodeWeights);
    assertEquals("[(390) (392)]", pending.getMolDistHist().toStringNodes());
    assertEquals(1, pending.getWeightPharmacophorePoint(1));
  }

  @Test
  void plainProjection() {
    var v = view(O, N, C);
    var m = v.getMolDistHist();
    assertEquals(compact(), m);
    m.setDistHist(0, 2, bin(0, 40));
    edges(v);
    var v2 = new MolDistHistViz(compact());
    assertEquals(v, v2);
    for (int mask = 1; mask < 8; mask++) {
      boolean[] keep = new boolean[3];
      for (int j = 0; j < 3; j++) keep[j] = (mask & (1 << j)) != 0;
      var reduced = v.copy(keep);
      assertEquals(Integer.bitCount(mask), reduced.getNumPPNodes());
      for (int i = 0, k = 0; i < 3; i++)
        if (keep[i]) {
          assertEquals(C + i, reduced.getNode(k).getInteractionType(0));
          for (int j = i + 1, l = k + 1; j < 3; j++)
            if (keep[j])
              assertArrayEquals(bin((2 * C + i + j) % 80, 100), reduced.getDistHist(k, l++));
          k++;
        }
      edges(v);
    }
  }

  @Test
  void projectionWeights() {
    for (boolean swap : new boolean[] {false, true}) {
      var v = view(C, N, O);
      v.setNodeWeight(0, .5);
      v.setNodeWeight(2, 2.5);
      if (swap) v.swapNodes(0, 2);
      for (int k = 0; k < 2; k++) {
        var m = v.getMolDistHist();
        edges(m);
        edges(v);
        assertEquals(PIN ? 1 : .5, v.getWeightPharmacophorePoint(0));
        assertEquals(PIN ? 1 : 2.5, v.getWeightPharmacophorePoint(2));
        assertEquals(1, m.getWeightPharmacophorePoint(2));
      }
      v.resetNodeWeights();
      assertEquals(1, v.getWeightPharmacophorePoint(2));
    }
  }

  private static Molecule3D ethanol() {
    var m = new Molecule3D();
    m.addAtom(6);
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, 1);
    m.addBond(1, 2, 1);
    m.setAtomX(1, .9);
    m.setAtomY(1, 1.2);
    m.setAtomX(2, 2.3);
    m.setAtomY(2, 1.2);
    m.setAtomZ(2, .3);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  @Test
  void atomGeometry() {
    var m = ethanol();
    var v = new MolDistHistViz(2, m);
    var p = point(C);
    p.addIndexOriginalAtom(0);
    p.addIndexOriginalAtom(1);
    var q = point(O);
    q.addIndexOriginalAtom(2);
    v.addNode(p);
    v.addNode(q);
    v.realize();
    v.setName("ethanol");
    assertEquals("ethanol", v.getName());
    v.recalculateCoordPPPoints();
    assertEquals(0, v.getIndexFromCoord(.45, .6, 0));
    assertEquals(1, v.getIndexFromCoord(2.3, 1.2, .3));
    assertEquals(1.5, v.getMaximumDistanceInPPPoint(0), 1e-12);
    assertEquals(0, v.getMaximumDistanceInPPPoint(1));
    assertFalse(v.isDonor(0));
    assertTrue(v.isDonor(1));
    assertTrue(v.isAcceptor(1));
    assertFalse(v.isAcceptor(0));
    m.setAtomX(1, 10);
    assertEquals(.9, v.getMolecule().getAtomX(1));
    v.getMolecule().setAtomX(1, 1.6);
    v.recalculateCoordPPPoints();
    assertEquals(0, v.getIndexFromCoord(.8, .6, 0));
    assertEquals(2, v.getMaximumDistanceInPPPoint(0), 1e-12);
    var w = v.copy();
    w.setName("copy");
    assertEquals("ethanol", v.getName());
    v.setMoleculeNull();
    assertNull(v.getMolecule());
    assertEquals("copy", w.getName());
  }

  private static void distances(MolDistHistViz v, double d) {
    double[][] a = {{0, d}, {d, 0}};
    v.setDistanceTables(Collections.singletonList(a));
    a[0][1] = 12;
    assertEquals((float) d, v.getDistanceTables().get(0)[0][1]);
    assertEquals((float) d, v.getDistanceTables().get(0)[1][0]);
  }

  @Test
  void tableStorage() {
    var v = view(O, C);
    distances(v, 1.23456789);
    distances(v, .25);
    assertEquals(1, v.getDistanceTables().size());
    v.set(new ArrayList<>(List.of(point(C), point(N))));
    assertTrue(v.isOnlyCarbon(0));
    assertEquals(1, v.getNumHeteroNodes());
    assertEquals(1, v.getNumCExclusiveNodes());
  }

  @Test
  void copyContext() {
    var v = view(DONOR_ID, ACCEPTOR_ID);
    v.setModeFlexophore(MODE_HARD_PPPOINTS);
    distances(v, 1.5);
    var d = view(C, O);
    d.set(ethanol());
    distances(d, 8);
    v.copy(d);
    assertEquals(PIN ? 8 : 1.5, d.getDistanceTables().get(0)[0][1]);
    assertEquals(PIN, d.getMolecule() != null);
    assertEquals(!PIN, d.isAcceptor(0));
    for (var w : List.of(v.copy(), new MolDistHistViz(v))) {
      assertTrue(w.isAcceptor(0));
      if (PIN) assertNull(w.getDistanceTables());
      else {
        assertEquals(1.5, w.getDistanceTables().get(0)[0][1]);
        w.getDistanceTables().get(0)[0][1] = 4;
        assertEquals(1.5, v.getDistanceTables().get(0)[0][1]);
      }
    }
    view(C, O).copy(d);
    if (PIN) assertNotNull(d.getDistanceTables());
    else assertNull(d.getDistanceTables());
  }

  private static MolDistHistViz isolated(int slot) {
    var m = new Molecule3D();
    int[] id = new int[3];
    for (int i = 0, j = 0; i < 4; i++) {
      if (i == slot) {
        int na = m.addAtom(11);
        m.setAtomCharge(na, 1);
      } else {
        id[j] = m.addAtom(new int[] {6, 8, 7}[j]);
        j++;
      }
    }
    m.addBond(id[0], id[1], 1);
    m.addBond(id[1], id[2], 1);
    m.ensureHelperArrays(Molecule.cHelperRings);
    var v = view(C, O);
    v.set(m);
    v.getNode(0).addIndexOriginalAtom(id[0]);
    v.getNode(1).addIndexOriginalAtom(id[1]);
    return v;
  }

  private static String retained(MolDistHistViz v) {
    var sub = v.getMoleculeRemovedUnrelatedAtoms();
    assertEquals(2, sub.getAllAtoms());
    assertEquals(4, v.getMolecule().getAllAtoms());
    assertEquals(2, v.getMolecule().getAllBonds());
    return sub.getAtomLabel(0) + sub.getAtomLabel(1) + " " + sub.getAllBonds();
  }

  @Test
  void trailingIon() {
    assertEquals("CO 1", retained(isolated(3)));
    assertEquals("CO 1", retained(isolated(2)));
  }

  @Test
  void originalIndices() {
    assertEquals(PIN ? "ON 1" : "CO 1", retained(isolated(0)));
    assertEquals(PIN ? "CN 0" : "CO 1", retained(isolated(1)));
  }

  @Test
  void blurControls() {
    var v = view(C, O);
    for (int pos = 0; pos < 80; pos++) {
      v.setDistHist(0, 1, bin(pos, 100));
      v.blurrSingleBinHistograms();
      byte[] expected = bin(pos, 100);
      for (int k : new int[] {pos - 1, pos + 1})
        if (k >= 0 && k < 80) {
          expected[k] = 20;
          expected[pos] -= 20;
        }
      assertArrayEquals(expected, v.getDistHist(0, 1));
      v.blurrSingleBinHistograms();
      assertArrayEquals(expected, v.getDistHist(1, 0));
      for (int count : new int[] {0, 1, 2}) {
        v.setDistHist(1, 0, bin(pos, count));
        v.blurrSingleBinHistograms();
        assertArrayEquals(bin(pos, count), v.getDistHist(0, 1));
      }
    }
  }
}
