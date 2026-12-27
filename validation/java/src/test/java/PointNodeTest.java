import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PointNodeTest {
  private static final boolean PIN = true;

  private static PPNodeViz visual(int... ids) {
    PPNodeViz v = new PPNodeViz();
    for (int id : ids) v.add(id);
    v.realize();
    return v;
  }

  private static PPNode molecule(String smiles) throws Exception {
    StereoMolecule m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    PPNode node = new PPNode();
    for (int i = 0; i < m.getAtoms(); i++)
      node.add(InteractionAtomTypeCalculator.getAtomType(m, i));
    node.realize();
    return node;
  }

  @Test
  void chemicalControls() throws Exception {
    // Atomic number in bits 0..6, sp2/sp3 in bits 7..8 and aromaticity in bit 12.
    PPNode alcohol = molecule("CCO"), ring = molecule("c1ccccc1"), aza = molecule("n1ccccc1");
    assertEquals("(390*2,392)", alcohol.toString());
    assertArrayEquals(alcohol.get(), molecule("OCC").get());
    assertFalse(alcohol.isAromatic(0));
    assertEquals(8, alcohol.getAtomicNo(1));
    assertTrue(alcohol.hasHeteroAtom());
    assertFalse(alcohol.isCarbonExclusiveNode());
    assertEquals(2.0 / 3, alcohol.getFractionCarbonInteractions());
    assertEquals("(4358*6)", ring.toString());
    assertTrue(ring.isAromatic(0));
    assertTrue(ring.isCarbonExclusiveNode());
    assertFalse(ring.containsHetero());
    assertEquals(1.0, ring.getFractionCarbonInteractions());
    assertEquals("(4358*5,4359)", aza.toString());
    assertTrue(aza.isAromatic(1));
    assertTrue(aza.containsHetero());
    assertEquals(7, PPNode.getAtomicNoFromInteractionType(4359));
    assertEquals(5.0 / 6, aza.getFractionCarbonInteractions());
    assertArrayEquals(aza.get(), molecule("C1=CC=NC=C1").get());
    PPNode hetero = PPNode.getHeteroOnlyNode(aza);
    assertEquals("(4359)", hetero.toString());
    assertEquals(0.0, hetero.getFractionCarbonInteractions());
    assertTrue(hetero.hasHeteroAtom());
  }

  @Test
  void packedRecords() {
    assertEquals(4, PPNode.getNumBytesEntry());
    PPNode node = PPNode.read("66051,4358*2,8,4358,8388735");
    assertEquals("(8,4358*3,66051,8388735)", node.toString());
    assertArrayEquals(
        new byte[] {8, 0, 0, 1, 6, 17, 0, 3, 3, 2, 1, 1, 127, 0, -128, 1}, node.get());
    PPNode fromArray = new PPNode();
    byte[] data = node.get().clone();
    fromArray.set(data, (byte) 4);
    assertSame(data, fromArray.get());
    fromArray.realize();
    assertArrayEquals(node.get(), fromArray.get());
    MolDistHist pair = new MolDistHist(2);
    pair.addNode(node);
    pair.addNode(PPNode.read("6"));
    pair.realize();
    assertArrayEquals(node.get(), pair.getNode(0).get());
    assertEquals("(6)", pair.getNode(1).toString());
    assertEquals(0, PPNode.read("").getInteractionTypeCount());
    assertTrue(PPNode.getDummy().containsInteractionID(PPNode.DUMMY_INTERACT_ID));
  }

  @Test
  void mergeDistinctTypes() {
    PPNodeViz a = new PPNodeViz(), b = visual(6, 8, 8);
    a.add(6);
    a.add(6);
    a.addIndexOriginalAtom(4);
    b.addIndexOriginalAtom(7);
    b.addIndexOriginalAtom(4);
    a.addAtoms(b);
    a.addAtoms(b);
    a.realize();
    assertEquals("(6*2,8)", a.toStringShort());
    assertEquals(Set.of(4, 7), a.getIndexOriginalAtoms());
    assertEquals(Set.of(4, 7), new HashSet<>(a.getListIndexOriginalAtoms()));
    int[] indices = a.getArrayIndexOriginalAtoms();
    Arrays.sort(indices);
    assertArrayEquals(new int[] {4, 7}, indices);
    assertFalse(a.containsInteractionID(7));
    assertFalse(a.equalAtoms(PPNode.read("6")));
    assertFalse(a.equalAtoms(PPNode.read("6,7")));
    assertEquals("(6,8*2)", b.toStringShort());
  }

  @Test
  void hardAndSoftLabels() {
    PPNodeViz soft = visual(390, 392, 390);
    assertEquals("(C.3-0-*2,O.3-0-)", soft.toStringPPNodeText());
    assertEquals("(390:C.3-0-*2,392:O.3-0-)", soft.toStringElusive());
    assertTrue(soft.toString().contains(soft.toStringPPNodeText()));
    PPNodeViz hard = visual(0, 1, 1, 2, 3, 5, 6);
    hard.setModeFlexophore(ConstantsFlexophore.MODE_HARD_PPPOINTS);
    assertEquals("(a,d*2,-,+,l,r)", hard.toStringLongHardPPPoint());
    assertTrue(hard.toString().contains(hard.toStringLongHardPPPoint()));
    assertEquals(ConstantsFlexophore.MODE_HARD_PPPOINTS, hard.getCopy().getModeFlexophore());
    hard.setModeFlexophore((byte) 2);
    assertThrows(RuntimeException.class, hard::toString);
  }

  @Test
  void copyControl() {
    PPNode source = PPNode.read("8*2"), copy = source.getCopy();
    assertNotSame(copy.get(), source.get());
    assertArrayEquals(copy.get(), source.get());
    copy.realize();
    assertTrue(copy.containsHetero());
    copy.add(8);
    copy.realize();
    assertEquals("(8*3)", copy.toString());
    assertEquals("(8*2)", source.toString());
    assertTrue(visual(8).getCopy().containsHetero());
  }

  @Test
  void copyFlag() {
    PPNode oxygen = PPNode.read("8"), carbon = PPNode.read("6");
    for (PPNode copy : new PPNode[] {oxygen.getCopy(), new PPNode(oxygen), new PPNodeViz(oxygen)}) {
      assertFalse(copy.isCarbonExclusiveNode());
      assertEquals(!PIN, copy.hasHeteroAtom());
      assertEquals(!PIN, copy.containsHetero());
    }
    oxygen.copy(carbon);
    assertTrue(oxygen.isCarbonExclusiveNode());
    assertEquals(PIN, oxygen.hasHeteroAtom());
  }

  @Test
  void visualCopy() {
    PPNodeViz a = visual(7, 7);
    assertEquals(-1, a.getIndex());
    assertEquals(-1, a.getMappingIndex());
    assertEquals(-1f, a.getSimilarityMappingNodes());
    assertEquals(0, a.getIndexSphereVisualization());
    assertFalse(a.isMarked());
    a.setIndex(4);
    a.setMappingIndex(11);
    a.setSimilarityMappingNodes(0.75f);
    a.setMarked(true);
    a.addIndexOriginalAtom(2);
    a.setCoordinates(-1, 3, 2);
    PPNodeViz b = a.getCopy();
    assertEquals(4, b.getIndex());
    assertEquals(11, b.getMappingIndex());
    assertEquals(0.75f, b.getSimilarityMappingNodes());
    assertTrue(b.isMarked());
    assertEquals("(7*2)", b.toStringShort());
    assertNotSame(a.getCoordinates(), b.getCoordinates());
    assertTrue(a.hasSamePosition(b));
    b.clearInfo();
    assertEquals(-1, b.getMappingIndex());
    assertEquals(11, a.getMappingIndex());
    b.addIndexOriginalAtom(9);
    assertEquals(Set.of(2), a.getIndexOriginalAtoms());
    a.resetInfoColor();
    assertEquals(-1, a.getMappingIndex());
  }

  @Test
  void selfCopy() {
    PPNode n = PPNode.read("6*2,8");
    n.copy(n);
    assertEquals(PIN ? "(0,0)" : "(6*2,8)", n.toString());
    PPNodeViz v = visual(8);
    v.addIndexOriginalAtom(3);
    v.copy(v);
    assertEquals(PIN ? "(0)" : "(8)", v.toStringShort());
    assertEquals(PIN ? Set.of() : Set.of(3), v.getIndexOriginalAtoms());
  }

  private static PPNodeViz restored(PPNodeViz v) throws Exception {
    ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    try (ObjectOutputStream out = new ObjectOutputStream(bytes)) {
      out.writeObject(v);
    }
    try (ObjectInputStream in =
        new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
      return (PPNodeViz) in.readObject();
    }
  }

  @Test
  void serializedMetadata() throws Exception {
    PPNodeViz v = visual(6);
    v.setIndex(5);
    v.addIndexOriginalAtom(3);
    v.setMarked(true);
    v.setCoordinates(1, 2, -3);
    PPNodeViz w = restored(v);
    assertEquals(5, w.getIndex());
    assertTrue(w.isMarked());
    assertEquals(Set.of(3), w.getIndexOriginalAtoms());
    assertTrue(v.hasSamePosition(w));
    assertNotSame(v.getCoordinates(), w.getCoordinates());
  }

  @Test
  void serializedInteractions() throws Exception {
    PPNodeViz v = restored(visual(390, 392, 390));
    assertEquals(PIN ? "()" : "(390*2,392)", v.toStringShort());
    assertEquals(!PIN, v.hasHeteroAtom());
    PPNodeViz hard = visual(0, 1);
    hard.setModeFlexophore(ConstantsFlexophore.MODE_HARD_PPPOINTS);
    PPNodeViz w = restored(hard);
    assertEquals(PIN ? 0 : 1, w.getModeFlexophore());
    assertEquals(PIN ? "()" : "(a,d)", w.toStringLongHardPPPoint());
  }

  @Test
  void interactionIdentity() {
    PPNode a = PPNode.read("7,6"), b = PPNode.read("6,7");
    assertEquals(a, b);
    assertEquals(b, a);
    assertEquals(a.hashCode(), b.hashCode());
    assertNotEquals(a, PPNode.read("6,8"));
    assertNotEquals(a, PPNode.read("6"));
    assertEquals(0, a.compareTo(b));
  }

  @Test
  void equalityContract() {
    PPNode a = PPNode.read("6,7"), b = PPNode.read("6*2,7");
    assertTrue(a.equalAtoms(b));
    assertEquals(a, b);
    assertEquals(b, a);
    assertEquals(!PIN, a.hashCode() == b.hashCode());
    assertEquals(PIN ? 2 : 1, new HashSet<>(List.of(a, b)).size());
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals("6,7"));
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals("6,7"));
      assertEquals(new PPNode().hashCode(), PPNode.read("").hashCode());
    }
  }

  @Test
  void frequencyControl() {
    PPNode n = PPNode.read("8,6*127");
    assertEquals("(6*127,8)", n.toString());
    assertEquals(127.0 / 128, n.getFractionCarbonInteractions());
    assertTrue(n.compareTo(PPNode.read("6*126,8")) > 0);
    assertTrue(PPNode.read("6*126,8").compareTo(n) < 0);
  }

  @Test
  void frequencyByte() {
    for (int count : new int[] {128, 200, 255}) {
      PPNode n = PPNode.read("8,6*" + count);
      assertEquals(count, Byte.toUnsignedInt(n.get()[3]));
      assertEquals(PIN ? "(6,8)" : "(6*" + count + ",8)", n.toString());
      assertEquals(!PIN, n.toStringText().contains("*" + count));
      assertEquals(!PIN, n.toStringElusive().contains("*" + count));
      assertEquals(!PIN, n.compareTo(PPNode.read("6*127,8")) > 0);
      double signed = (byte) count;
      assertEquals(
          PIN ? signed / (signed + 1) : count / (count + 1.0), n.getFractionCarbonInteractions());
    }
    PPNode full = PPNode.read("6*255");
    if (PIN) {
      full.add(6);
      full.realize();
      assertEquals(0, full.get()[3]);
    } else {
      assertThrows(IllegalStateException.class, () -> full.add(6));
      assertEquals("(6*255)", full.toString());
      assertTrue(PPNode.read("16777214*255").compareTo(PPNode.read("16777214*127")) > 0);
    }
  }

  private static PPNode many() {
    PPNode n = new PPNode();
    for (int id = 1; id <= 127; id++) n.add(id);
    return n;
  }

  @Test
  void distinctTypeControl() {
    PPNode n = many();
    n.add(127);
    n.realize();
    assertEquals(127, n.getInteractionTypeCount());
    assertEquals(127, n.getInteractionType(126));
    assertEquals(2, n.get()[507]);
    assertEquals(508, n.get().length);
  }

  @Test
  void distinctTypeOverflow() {
    PPNode n = many();
    if (PIN) {
      n.add(128);
      assertEquals(-128, n.getInteractionTypeCount());
      assertThrows(NegativeArraySizeException.class, n::realize);
    } else {
      assertThrows(IllegalStateException.class, () -> n.add(128));
      n.realize();
      assertEquals(127, n.getInteractionTypeCount());
      assertFalse(n.containsInteractionID(128));
    }
  }

  @Test
  void identifierRange() {
    PPNode n = PPNode.read("0,16777214");
    assertEquals(0, n.getInteractionType(0));
    assertEquals(16777214, n.getInteractionType(1));
    assertThrows(RuntimeException.class, () -> new PPNode().add(16777216));
  }

  @Test
  void negativeIdentifier() {
    for (int id : new int[] {-1, -2, Integer.MIN_VALUE}) {
      PPNode n = new PPNode();
      if (PIN) {
        n.add(id);
        n.realize();
        assertEquals(id & 0xffffff, n.getInteractionType(0));
      } else {
        assertThrows(IllegalArgumentException.class, () -> n.add(id));
        assertEquals(0, n.getInteractionTypeCount());
      }
    }
  }

  @Test
  void coordinateControl() {
    PPNodeViz a = visual(6), b = visual(6);
    Coordinates c = new Coordinates(0, 0, 1e-5);
    b.setCoordinates(c);
    c.z = 1;
    assertTrue(a.hasSamePosition(b));
    b.setX(-2e-5);
    assertFalse(a.hasSamePosition(b));
    b.setX(0);
    b.setY(2e-5);
    assertFalse(a.hasSamePosition(b));
    b.setY(0);
    b.setZ(-2e-5);
    assertFalse(a.hasSamePosition(b));
    assertEquals(0, b.getX());
    assertEquals(0, b.getY());
    assertEquals(-2e-5, b.getZ());
  }

  @Test
  void coordinateReset() {
    PPNodeViz n = visual(7);
    n.setCoordinatesNull();
    assertNull(n.getCoordinates());
    if (PIN) {
      assertThrows(NullPointerException.class, n::getCopy);
      assertThrows(NullPointerException.class, n::toString);
      assertThrows(NullPointerException.class, () -> n.setCoordinates(1, 2, 3));
      assertThrows(NullPointerException.class, () -> n.setCoordinates(new Coordinates(1, 2, 3)));
    } else {
      PPNodeViz copy = n.getCopy();
      assertNull(copy.getCoordinates());
      assertEquals("(7)", copy.toStringShort());
      assertTrue(copy.toString().contains("coord null"));
      n.setCoordinates(1, 2, 3);
      copy.setCoordinates(new Coordinates(1, 2, 3));
      assertTrue(copy.hasSamePosition(n));
      assertEquals(3, copy.getZ());
    }
  }
}
