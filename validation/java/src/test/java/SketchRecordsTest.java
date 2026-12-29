import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.util.Sketch;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SketchRecordsTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  // Sketch tags are bytes. Each little-endian length includes its own two bytes.
  private static class Drawing {
    final ByteBuffer buf = ByteBuffer.allocate(32768).order(ByteOrder.LITTLE_ENDIAN);

    Drawing(int count) {
      number(1, 4);
      word(2, count);
    }

    void tag(int key, int bytes) {
      buf.put((byte) key).putShort((short) (bytes + 2));
    }

    void number(int key, int val) {
      tag(key, 1);
      buf.put((byte) val);
    }

    void word(int key, int val) {
      tag(key, 2);
      buf.putShort((short) val);
    }

    void box(int object, int x, int y) {
      number(3, object);
      tag(13, 8);
      for (int v : new int[] {x, y, x + 60, y + 10}) buf.putShort((short) v);
    }

    void start(int count) {
      number(3, 12);
      tag(19, 0);
      word(2, count);
    }

    void atom(String symbol, int x, int y) {
      number(3, 33);
      tag(22, 8);
      buf.putFloat(x).putFloat(y);
      tag(232, symbol.length() + 1);
      buf.put((byte) symbol.length());
      for (char c : symbol.toCharArray()) buf.put((byte) c);
    }

    void bond(int a, int b, int order, int stereo) {
      number(3, 32);
      tag(39, 4);
      buf.putShort((short) a).putShort((short) b);
      number(40, order);
      number(41, stereo);
    }

    void wedge(int x, int stereo, boolean marked) {
      start(marked ? 8 : 7);
      atom("C", x, 100);
      atom("F", x + 100, 100);
      atom("Cl", x - 50, 185);
      atom("Br", x - 50, 15);
      bond(0, 1, 1, stereo);
      bond(0, 2, 1, 0);
      bond(0, 3, 1, 0);
      if (marked) box(19, x + 120, 10);
      tag(20, 0);
    }

    byte[] end() {
      tag(20, 0);
      return Arrays.copyOf(buf.array(), buf.position());
    }
  }

  private static StereoMolecule read(byte[] bytes) throws IOException {
    var m = new StereoMolecule();
    assertTrue(Sketch.createMolFromSketchBuffer(m, bytes));
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static Reaction reaction(byte[] bytes) throws IOException {
    var r = new Reaction();
    assertTrue(Sketch.createReactionFromSketchBuffer(r, bytes));
    return r;
  }

  private static StereoMolecule parse(String smiles) {
    var p = new SmilesParser();
    p.setRandomSeed(45);
    var m = p.parseMolecule(smiles);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void independentRecords() throws Exception {
    var d = new Drawing(1);
    d.start(5);
    d.atom("C", 0, 0);
    d.number(29, 20);
    d.word(96, 301);
    d.atom("O", 100, 0);
    d.atom("O", 0, 100);
    d.number(27, 15);
    d.bond(0, 1, 2, 0);
    d.bond(0, 2, 1, 0);
    d.tag(20, 0);
    var record = d.end();
    var m = read(record);
    assertEquals(3, m.getAllAtoms());
    assertEquals(2, m.getAllBonds());
    assertEquals(13, m.getAtomMass(0));
    assertEquals(301, m.getAtomMapNo(0));
    assertEquals(-1, m.getAtomCharge(2));
    assertEquals(2, m.getBondOrder(m.getBond(0, 1)));
    assertEquals(1, m.getBondOrder(m.getBond(0, 2)));
    assertEquals(-1, m.getBond(1, 2));
    assertFalse(Sketch.createReactionFromSketchBuffer(new Reaction(), record));
    assertNull(Sketch.createSketchFromMol(new StereoMolecule()));
    assertFalse(Sketch.writeMolSketchFile(new StereoMolecule(), new ByteArrayOutputStream()));
    assertFalse(Sketch.createMolFromSketchBuffer(new StereoMolecule(), new Drawing(0).end()));
    // Stream order is product, arrow, reactant. The arrow lies between the labels.
    for (int arrow : List.of(4, 14)) {
      d = new Drawing(3);
      d.start(1);
      d.atom("O", 300, 0);
      d.tag(20, 0);
      d.box(arrow, 100, 0);
      d.start(1);
      d.atom("N", 10, 0);
      d.tag(20, 0);
      var r = reaction(d.end());
      assertEquals(1, r.getReactants());
      assertEquals(1, r.getProducts());
      assertEquals(7, r.getReactant(0).getAtomicNo(0));
      assertEquals(8, r.getProduct(0).getAtomicNo(0));
    }
  }

  @Test
  void drawingFlags() throws Exception {
    for (int stereo : List.of(1, 6))
      for (boolean marked : List.of(false, true)) {
        var d = new Drawing(marked ? 2 : 1);
        d.wedge(100, stereo, false);
        if (marked) d.box(19, 300, 0);
        var m = read(d.end());
        assertEquals(marked ? cESRTypeAbs : cESRTypeAnd, m.getAtomESRType(0));
        assertEquals(stereo == 1 ? cAtomParity1 : cAtomParity2, m.getAtomParity(0));
      }
  }

  @Test
  void localChirality() throws Exception {
    for (int stereo : List.of(1, 6)) {
      var d = new Drawing(1);
      d.wedge(100, stereo, true);
      var m = read(d.end());
      assertEquals(stereo == 1 ? cAtomParity1 : cAtomParity2, m.getAtomParity(0));
      assertEquals(PIN ? cESRTypeAnd : cESRTypeAbs, m.getAtomESRType(0));
    }
    var both = new Drawing(3);
    both.wedge(100, 1, true);
    both.wedge(500, 6, false);
    both.box(19, 750, 0);
    var global = read(both.end());
    assertEquals(cESRTypeAbs, global.getAtomESRType(0));
    assertEquals(cESRTypeAbs, global.getAtomESRType(4));
    var mixed = new Drawing(2);
    mixed.wedge(100, 1, true);
    mixed.wedge(500, 6, false);
    var m = read(mixed.end());
    assertEquals(PIN ? cESRTypeAnd : cESRTypeAbs, m.getAtomESRType(0));
    assertEquals(cESRTypeAnd, m.getAtomESRType(4));
    for (String marker : List.of("@", "@@")) {
      var original = parse("C[C" + marker + "H](Cl)O");
      assertEquals(cESRTypeAbs, original.getAtomESRType(1));
      var out = read(Sketch.createSketchFromMol(original));
      assertEquals(original.getAtomParity(1), out.getAtomParity(1));
      assertEquals(PIN ? cESRTypeAnd : cESRTypeAbs, out.getAtomESRType(1));
      assertEquals(!PIN, original.getIDCode().equals(out.getIDCode()));
    }
  }

  private static StereoMolecule point(int z, int x, int y) {
    var m = new StereoMolecule();
    m.addAtom(z);
    m.setAtomX(0, x);
    m.setAtomY(0, y);
    return m;
  }

  private static Reaction pair(int offset, int y) {
    var r = new Reaction();
    r.addReactant(point(6, offset, y));
    r.addProduct(point(8, offset + 1, y));
    return r;
  }

  private static List<Integer> roles(Reaction r) {
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    return List.of(r.getReactant(0).getAtomicNo(0), r.getProduct(0).getAtomicNo(0));
  }

  @Test
  void coordinateControls() throws Exception {
    for (int offset : new int[] {-9, -1, 0, 2, 7}) {
      var input = pair(offset, 0);
      var r = reaction(Sketch.createSketchFromReaction(input));
      assertEquals(List.of(6, 8), roles(r));
      assertEquals(4000, r.getProduct(0).getAtomX(0) - r.getReactant(0).getAtomX(0));
      assertEquals(offset, input.getReactant(0).getAtomX(0));
    }
    var m = point(6, 3, 4);
    int o = m.addAtom(8);
    m.setAtomX(o, 6);
    m.setAtomY(o, 4);
    m.addBond(0, o, 1);
    var out = read(Sketch.createSketchFromMol(m));
    assertEquals(1440, out.getAtomX(0));
    assertEquals(2880, out.getAtomX(1));
    assertEquals(1920, out.getAtomY(0));
  }

  @Test
  void coordinateRange() throws Exception {
    for (int x : new int[] {0, 3}) {
      var out = read(Sketch.createSketchFromMol(point(11, x, x)));
      if (PIN) {
        assertFalse(Double.isFinite(out.getAtomX(0)));
        assertFalse(Double.isFinite(out.getAtomY(0)));
      } else {
        assertEquals(x, out.getAtomX(0));
        assertEquals(x, out.getAtomY(0));
      }
    }
    for (int y : new int[] {-10, 0, 10}) {
      var input = pair(8, y);
      var r = reaction(Sketch.createSketchFromReaction(input));
      assertEquals(PIN ? List.of(8, 6) : List.of(6, 8), roles(r));
      assertEquals(8, input.getReactant(0).getAtomX(0));
      assertEquals(y, input.getProduct(0).getAtomY(0));
      if (!PIN)
        for (int i = 0; i < 2; i++) {
          assertEquals(4000 * i, r.getMolecule(i).getAtomX(0));
          assertEquals(0, r.getMolecule(i).getAtomY(0));
        }
    }
    for (boolean tall : List.of(false, true)) {
      var r = new Reaction();
      for (int i = 0; i < 4; i++) {
        var m = point(6 + i, 24 + i, tall ? 30 * (i / 2) : 30);
        if (i < 2) r.addReactant(m);
        else r.addProduct(m);
      }
      var record = Sketch.createSketchFromReaction(r);
      var rects = boxes(record);
      assertEquals(List.of(9, 4, 9), rects.stream().map(box -> box.get(0)).toList());
      if (!PIN) {
        var decoded = reaction(record);
        assertEquals(2, decoded.getReactants());
        assertEquals(2, decoded.getProducts());
        for (int i = 0; i < 3; i++) {
          var box = rects.get(i);
          assertTrue(decoded.getMolecule(i).getAtomX(0) < box.get(1));
          assertTrue(box.get(1) < box.get(3));
          assertTrue(box.get(3) < decoded.getMolecule(i + 1).getAtomX(0));
          int cy = tall && i == 2 ? 32757 : 0;
          assertEquals(cy - (i == 1 ? 0 : 10), box.get(2));
          assertEquals(cy + (i == 1 ? 0 : 10), box.get(4));
        }
      }
    }
  }

  // Read the arrow and both plus signs directly from the drawing, without the OCL decoder.
  private static List<List<Integer>> boxes(byte[] record) {
    var data = ByteBuffer.wrap(record).order(ByteOrder.LITTLE_ENDIAN);
    var boxes = new ArrayList<List<Integer>>();
    int object = 0;
    while (data.hasRemaining()) {
      int tag = Byte.toUnsignedInt(data.get());
      int end = data.position() + Short.toUnsignedInt(data.getShort());
      if (tag == 3) object = Byte.toUnsignedInt(data.get());
      if (tag == 13)
        boxes.add(
            List.of(
                object,
                (int) data.getShort(),
                (int) data.getShort(),
                (int) data.getShort(),
                (int) data.getShort()));
      data.position(end);
    }
    return boxes;
  }

  private static StereoMolecule chain(int size) {
    var m = new StereoMolecule();
    for (int i = 0; i < size; i++) {
      m.addAtom(i == 0 ? 7 : i == size - 1 ? 8 : 6);
      m.setAtomX(i, i);
      m.setAtomY(i, i % 2);
      if (i > 0) m.addBond(i - 1, i, 1);
    }
    return m;
  }

  private static void chainCheck(StereoMolecule m, int size) {
    assertEquals(size, m.getAllAtoms());
    assertEquals(size - 1, m.getAllBonds());
    m.ensureHelperArrays(cHelperNeighbours);
    for (int i = 0; i < size; i++) {
      assertEquals(i == 0 ? 7 : i == size - 1 ? 8 : 6, m.getAtomicNo(i));
      if (i > 0) assertEquals(1, m.getBondOrder(m.getBond(i - 1, i)));
    }
  }

  @Test
  void chainControls() throws Exception {
    for (int n : new int[] {2, 255, 256}) chainCheck(read(Sketch.createSketchFromMol(chain(n))), n);
  }

  @Test
  void readerGrowth() throws Exception {
    for (int n : new int[] {257, 513}) {
      var bytes = Sketch.createSketchFromMol(chain(n));
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> read(bytes));
      else chainCheck(read(bytes), n);
    }
  }

  private static List<String> checkParticipants(Reaction r) {
    assertEquals(2, r.getReactants());
    assertEquals(2, r.getProducts());
    var keys = new ArrayList<String>();
    for (int i = 0; i < 4; i++) {
      var m = r.getMolecule(i);
      m.ensureHelperArrays(cHelperCIP);
      keys.add(m.getIDCode());
      if (i % 2 == 0) {
        assertEquals(cESRTypeAbs, m.getAtomESRType(1));
        assertEquals(i == 0 ? 2 : 1, m.getAtomParity(1));
      }
      assertEquals(i % 2 == 0 ? 301 : 302, m.getAtomMapNo(0));
    }
    return keys;
  }

  private static Reaction drawing(int x, int y) {
    var r = new Reaction();
    int i = 0;
    for (String s : List.of("C[C@H](Cl)O", "CC", "C[C@@H](Cl)O", "CC")) {
      var m = parse(s);
      m.setAtomMapNo(0, i % 2 == 0 ? 301 : 302, false);
      for (int j = 0; j < m.getAtoms(); j++) {
        m.setAtomX(j, m.getAtomX(j) + 10 * i + x);
        m.setAtomY(j, m.getAtomY(j) + y);
      }
      if (i++ < 2) r.addReactant(m);
      else r.addProduct(m);
    }
    return r;
  }

  @Test
  void fileStreamAndBuffer() throws Exception {
    var m = parse("[13CH3]C(=O)[O-]");
    m.setAtomMapNo(0, 301, false);
    var output = new ByteArrayOutputStream();
    var file = dir.resolve("mol.skc").toString();
    assertTrue(Sketch.writeMolSketchFile(m, output));
    assertTrue(Sketch.writeMolSketchFile(m, file));
    assertArrayEquals(Sketch.createSketchFromMol(m), output.toByteArray());
    assertArrayEquals(output.toByteArray(), Files.readAllBytes(Path.of(file)));
    var out = new StereoMolecule();
    assertTrue(Sketch.createMolFromSketchFile(out, file));
    assertEquals(301, out.getAtomMapNo(0));
    assertEquals(13, out.getAtomMass(0));
    assertEquals(-1, out.getAtomCharge(3));
    assertEquals(m.getIDCode(), out.getIDCode());
    var r = drawing(0, 0);
    var expected = checkParticipants(r);
    output.reset();
    file = dir.resolve("rxn.skc").toString();
    assertTrue(Sketch.writeReactionSketchFile(r, output));
    assertTrue(Sketch.writeReactionSketchFile(r, file));
    assertArrayEquals(Sketch.createSketchFromReaction(r), output.toByteArray());
    assertArrayEquals(output.toByteArray(), Files.readAllBytes(Path.of(file)));
    var loaded = new Reaction();
    assertTrue(Sketch.createReactionFromSketchFile(loaded, file));
    assertEquals(expected, checkParticipants(loaded));
    assertEquals(expected, checkParticipants(reaction(Sketch.createSketchFromReactionOLd(r))));
    assertEquals(expected, checkParticipants(r));
  }
}
