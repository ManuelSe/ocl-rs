import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.entity.*;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexophoreEntityTest {
  private static final boolean PIN = true;

  private static String code(String smiles) {
    return new SmilesParser().parseMolecule(smiles).getIDCode();
  }

  private static byte[] peak(int bin) {
    byte[] h = new byte[80];
    h[bin] = 100;
    return h;
  }

  private static Linker linker(int id, byte[] h) {
    var l = new Linker(id);
    l.setIdCode(code("CC"));
    l.setDistanceHistogram(h);
    return l;
  }

  private static FlexophorePoint point(int id, byte... types) {
    var p = new FlexophorePoint(id);
    p.setIdCode(code("N"));
    p.setInteractionType(types);
    return p;
  }

  @Test
  void path() {
    // N-C-C-O. A point id, a linker id and an original atom index occupy different namespaces.
    var m = new SmilesParser().parseMolecule("NCCO");
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var left = point(12, (byte) Functionality.DONOR.getIndex());
    var right = new FlexophorePoint(23);
    right.setInteractionType(new byte[] {(byte) Functionality.ACCEPTOR.getIndex()});
    right.setIdCode(code("O"));
    left.addOriginalAtomIndex(0);
    right.addOriginalAtomIndex(3);
    var link = linker(35, peak(7));
    link.setIdFlexophorePoint1(left.getId());
    link.setIdFlexophorePoint2(right.getId());
    link.addOriginalAtomIndex(1);
    link.addOriginalAtomIndex(new int[] {2});
    left.addArrOriginalAtomIndexRGroups(new AtomIndexLinkerId(0, 1, link.getId()));
    var reverse = new AtomIndexLinkerId();
    reverse.setAtomIndexConnectionFlexophorePoint(3);
    reverse.setAtomIndexFirstLinkerAtom(2);
    reverse.setLinkerId(link.getId());
    right.addArrOriginalAtomIndexRGroups(reverse);
    assertEquals(12, link.getIdFlexophorePoint1());
    assertEquals(23, link.getIdFlexophorePoint2());
    int[] path = link.getOriginalAtomIndex();
    assertArrayEquals(new int[] {1, 2}, path);
    assertTrue(m.getBond(path[0], path[1]) >= 0);
    for (var p : List.of(left, right)) {
      var a = p.getAtomIndexLinkerId().getFirst();
      assertEquals(35, a.getLinkerId());
      int endpoint = p.getOriginalAtomIndex().getFirst();
      assertEquals(endpoint, a.getAtomIndexConnectionFlexophorePoint());
      int next = a.getAtomIndexFirstLinkerAtom();
      assertEquals(p == left ? path[0] : path[1], next);
      assertTrue(m.getBond(endpoint, next) >= 0);
      assertTrue(a.toString().contains("linkerId=35"));
      assertTrue(p.toString().contains(a.toString()));
    }
    var saved = left.getOriginalAtomIndex();
    left.clearOriginalAtomIndex();
    assertTrue(left.getOriginalAtomIndex().isEmpty());
    assertEquals(List.of(0), saved);
    assertEquals(1, left.getAtomIndexLinkerId().size());
  }

  @Test
  void labeledPoints() {
    var types =
        Map.of(
            Functionality.DONOR,
            "d",
            Functionality.ACCEPTOR,
            "a",
            Functionality.NEG_CHARGE,
            "-",
            Functionality.POS_CHARGE,
            "+",
            Functionality.AROM_RING,
            "r");
    for (var entry : types.entrySet())
      assertEquals(
          entry.getValue(),
          ConstantsFlexophoreHardPPPoints.toStringPPPoints(entry.getKey().getIndex()));
    assertEquals(
        "l", ConstantsFlexophoreHardPPPoints.toStringPPPoints(PharmacophoreCalculator.LIPO_ID));
    var node = new PPNode();
    node.add(7);
    node.realize();
    var codec = new Canonizer(new SmilesParser().parseMolecule("CN"));
    var r = new PPNodeRGroup(node, codec.getIDCode());
    assertEquals(7, r.getInteractionType(0));
    assertNotSame(node.get(), r.get());
    assertEquals(codec.getIDCode(), r.getIdCode());
    assertNull(r.getCoordinates());
    var s = new PPNodeRGroup();
    s.setIdCode(code("CO"));
    assertEquals(code("CO"), s.getIdCode());
    s.set(codec.getIDCode(), codec.getEncodedCoordinates());
    assertEquals(r.getIdCode(), s.getIdCode());
    assertEquals(codec.getEncodedCoordinates(), s.getCoordinates());
    assertEquals(
        2, new IDCodeParser().getCompactMolecule(s.getIdCode(), s.getCoordinates()).getAtoms());
  }

  @Test
  void graphEdge() {
    var m = new Molecule3D(new SmilesParser().parseMolecule("NCCO"));
    m.ensureHelperArrays(Molecule.cHelperRings);
    m.getAtomCoordinates(0).set(-2, 4, 7);
    m.getAtomCoordinates(3).set(1, 4, 11);
    var edge = linker(17, peak(10));
    var graph = new MolDistHistVizFrag(2, m);
    var nodes = new ArrayList<PPNodeViz>();
    for (int i : new int[] {0, 3}) {
      var p = new PPNodeViz();
      p.setIndex(nodes.size());
      p.add(m.getAtomicNo(i));
      p.addIndexOriginalAtom(i);
      p.setCoordinates(m.getAtomCoordinates(i));
      nodes.add(p);
    }
    graph.set(nodes);
    graph.setDistHist(0, 1, edge.getDistanceHistogram());
    graph.realize();
    assertArrayEquals(peak(10), graph.getDistHist(1, 0));
    assertEquals(
        5, graph.getNode(0).getCoordinates().distance(graph.getNode(1).getCoordinates()), 1e-12);
    assertNotSame(m, graph.getMolecule());
    assertEquals(code("CC"), edge.getIdCode());
  }

  @Test
  void structuralKeys() {
    var a = point(1, (byte) 6, (byte) 7);
    var b = new FlexophorePoint(9);
    byte[] input = {6, 7};
    b.setInteractionType(input);
    b.setIdCode(a.getIdCode());
    input[0] = 8;
    b.addOriginalAtomIndex(81);
    b.addArrOriginalAtomIndexRGroups(new AtomIndexLinkerId(81, 82, 100));
    b.calculateHashCode();
    assertTrue(a.equals(b) && b.equals(a));
    assertEquals(a.hashCode(), b.hashCode());
    assertEquals("6; 7", b.toStringInteractionTypes());
    assertFalse(a.equals(point(1, (byte) 7, (byte) 6)));
    assertFalse(a.equals(point(1, (byte) 6)));
    b.setIdCode(code("O"));
    assertFalse(a.equals(b));
    assertFalse(a.equals(null));
    var x = linker(2, peak(10));
    var y = new Linker(4);
    assertFalse(x.equals(y));
    y.setDistanceHistogram(peak(10));
    assertFalse(x.equals(y));
    y.setIdCode(x.getIdCode());
    y.setIdFlexophorePoint1(32);
    y.setIdFlexophorePoint2(21);
    y.addOriginalAtomIndex(new int[] {6, 7});
    y.calculateHashCode();
    assertTrue(x.equals(y) && y.equals(x));
    assertEquals(x.hashCode(), y.hashCode());
    assertFalse(x.equals(linker(2, peak(11))));
    assertFalse(x.equals(a));
    y.setIdCode(code("CN"));
    assertFalse(x.equals(y));
  }

  private static void lookup(Object changed, Object fresh) {
    // Finish all edits before insertion.
    assertEquals(fresh, changed);
    assertEquals(changed, fresh);
    var set = new HashSet<>();
    set.add(changed);
    assertEquals(!PIN, changed.hashCode() == fresh.hashCode());
    assertEquals(!PIN, set.contains(fresh));
    set.add(fresh);
    assertEquals(PIN ? 2 : 1, set.size());
  }

  private static void histogramEdits() {
    for (int bin = 0; bin < 80; bin++)
      for (boolean supplied : List.of(true, false)) {
        byte[] input = peak(bin);
        var edge = linker(4, input);
        var h = supplied ? input : edge.getDistanceHistogram();
        int next = (bin + 1) % 80;
        h[bin] = 0;
        h[next] = 100;
        assertArrayEquals(peak(next), edge.getDistanceHistogram());
        lookup(edge, linker(7, peak(next)));
      }
  }

  private static void pointEdits() {
    var a = point(1, (byte) 6, (byte) 7);
    a.getInteractionTypes().set(1, 8);
    lookup(a, point(2, (byte) 6, (byte) 8));
    var b = point(2, (byte) 6, (byte) 7);
    b.getInteractionTypes().add(8);
    lookup(b, point(1, (byte) 6, (byte) 7, (byte) 8));
  }

  private static void transitivity() {
    var first = linker(1, peak(7));
    var second = linker(2, peak(8));
    var shortBins = new byte[40];
    shortBins[4] = 100;
    var differentWidth = linker(3, shortBins);
    assertFalse(first.equals(second));
    assertEquals(PIN, first.equals(differentWidth));
    assertEquals(PIN, differentWidth.equals(second));
  }

  private static void unassigned() {
    var p = new FlexophorePoint(1);
    assertNull(p.getIdCode());
    assertEquals(-1, p.hashCode());
    if (PIN) assertThrows(NullPointerException.class, () -> p.equals(p));
    else {
      assertTrue(p.equals(p));
      assertFalse(p.equals(point(1, (byte) 7)));
    }
  }

  // flexentity-001
  @Test
  void currentKeys() {
    assertAll(
        FlexophoreEntityTest::histogramEdits,
        FlexophoreEntityTest::pointEdits,
        FlexophoreEntityTest::transitivity,
        FlexophoreEntityTest::unassigned);
  }
}
