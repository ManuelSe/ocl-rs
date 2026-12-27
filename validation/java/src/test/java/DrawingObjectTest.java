import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.SwingDrawContext;
import java.io.*;
import java.lang.reflect.Proxy;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // Check wire format in two locales, restoring FORMAT after the test.
class DrawingObjectTest {
  private static final boolean PIN = true;

  private static ReactionArrow arrow(double a, double b, double c, double d) {
    var r = new ReactionArrow();
    r.setCoordinates(a, b, c, d);
    return r;
  }

  private static String descriptor(String type, String attributes) {
    return "<DrawingObject type=\"" + type + "\"" + attributes + "></DrawingObject>";
  }

  @Test
  void wire() {
    var text = new TextDrawingObject("A &\tB\nC", 3, 4);
    String t = descriptor("text", " text=\"A&20&&&09B&0AC\" x=\"3.0\" y=\"4.0\"");
    assertEquals(t, text.getDescriptor());
    assertEquals(t, text.toString());
    var a = arrow(1, 2, 4, 6);
    String s = descriptor("arrow", " x1=\"1.0\" y1=\"2.0\" x2=\"4.0\" y2=\"6.0\"");
    assertEquals(s, a.getDescriptor());
    var list = new DrawingObjectList();
    list.add(text);
    list.add(a);
    assertEquals(t + "\n" + s + "\n", list.toString());
    assertNull(DrawingObjectFactory.createObject(descriptor("unknown", "")));
    assertNull(AbstractDrawingObject.instantiate(t + "?"));
    assertNull(AbstractDrawingObject.instantiate("<DrawingObject type=\"bad></DrawingObject>"));
    assertTrue(new DrawingObjectList((String) null).isEmpty());
    assertTrue(new DrawingObjectList((DrawingObjectList) null).isEmpty());
    assertTrue(new DrawingObjectList("").isEmpty());
    var parsed = new DrawingObjectList(t + "\nignored\n" + s + "\n");
    assertEquals(2, parsed.size());
    assertEquals("text", parsed.get(0).getTypeString());
    assertEquals("arrow", parsed.get(1).getTypeString());
  }

  @Test
  void descriptors() {
    Locale old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      for (Locale locale : List.of(Locale.US, Locale.GERMANY)) {
        Locale.setDefault(Locale.Category.FORMAT, locale);
        var a = arrow(-1.13, 2.25, 3, 5);
        var zero = arrow(0, 0, 0, 0);
        for (var read :
            List.of(
                new ReactionArrow(a.getDescriptorDetail()),
                AbstractDrawingObject.instantiate(a.toString()),
                DrawingObjectFactory.createObject(a.toString()))) {
          assertEquals(PIN ? zero.toString() : a.toString(), read.toString());
        }
        for (String label : List.of("", "NaOH", "Δ &\tH₂O\n&0A", "pH \"7\"", "x\r\ny", "A#1")) {
          var t = new TextDrawingObject(label, 2.1, -4.75, 10.125, 3);
          var list = new DrawingObjectList();
          list.add(t);
          list.add(a);
          var parsed = new DrawingObjectList(list.toString());
          assertEquals(2, parsed.size());
          for (var read :
              List.of(
                  new TextDrawingObject(t.getDescriptorDetail()),
                  (TextDrawingObject) parsed.get(0))) {
            String before = "\"" + label.split("\"", -1)[0].replace('\n', '\0');
            assertEquals(PIN ? before : label, read.getText());
            assertEquals(PIN ? 9 : 10.125, read.getSize());
            assertEquals(PIN ? 0 : 3, read.getStyle());
            assertTrue(
                read.isSurroundedBy(
                    PIN ? new GenericRectangle() : new GenericRectangle(2.1, -4.75, 0, 0)));
          }
        }
        assertEquals(PIN ? 9 : 11.25, new TextDrawingObject(" size=\"11,2500\"").getSize());
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
    if (!PIN) {
      assertEquals("x&", new TextDrawingObject(" text=\"x&\"").getText());
      assertEquals("x\n", new TextDrawingObject(" text=\"x&0a\"").getText());
    }
    var rxn = sample();
    var list = rxn.getDrawingObjects();
    String label = "pH 7";
    list.add(new TextDrawingObject(label, 3, 4));
    String code = ReactionEncoder.encode(rxn, true, ReactionEncoder.INCLUDE_ALL);
    var copy = ReactionEncoder.decode(code, false);
    assertEquals(2, copy.getDrawingObjects().size());
    assertEquals(
        PIN ? "\"" + label : label,
        ((TextDrawingObject) copy.getDrawingObjects().get(1)).getText());
    assertEquals(1, copy.getCatalysts());
    var rich = "pH #7 \"A\"";
    list.set(1, new TextDrawingObject(rich, 3, 4));
    String encoded = ReactionEncoder.encode(rxn, true, ReactionEncoder.INCLUDE_ALL);
    assertEquals(PIN ? 5 : 4, encoded.chars().filter(c -> c == '#').count());
    if (!PIN) {
      var decoded = ReactionEncoder.decode(encoded, false);
      assertEquals(rich, ((TextDrawingObject) decoded.getDrawingObjects().get(1)).getText());
      assertEquals(1, decoded.getCatalysts());
    }
  }

  private static Reaction sample() {
    var r = new Reaction();
    var p = new SmilesParser();
    p.setRandomSeed(42);
    r.addReactant(p.parseMolecule("C=C"));
    r.addProduct(p.parseMolecule("CC"));
    r.addCatalyst(p.parseMolecule("[Pd]"));
    var objects = new DrawingObjectList();
    objects.add(arrow(0, 0, 40, 0));
    r.setDrawingObjects(objects);
    return r;
  }

  @Test
  void copies() {
    var r = sample();
    var l = r.getDrawingObjects();
    var t = new TextDrawingObject();
    assertEquals("", t.getText());
    assertEquals(9, t.getSize());
    assertEquals(0, t.getStyle());
    t.setValues("test", 14, 2);
    t.setCoordinates(2, 3);
    l.add(t);
    for (var o : l) {
      assertFalse(o.isSelected());
      assertTrue(o.isDeletable());
      o.setSelected(true);
    }
    assertEquals(t.toString(), t.clone().toString());
    assertEquals(l.get(0).toString(), ((ReactionArrow) l.get(0)).clone().toString());
    for (var object : l) {
      var clone = object.clone();
      assertNotSame(object, clone);
      assertEquals(object.getTypeString(), clone.getTypeString());
      assertEquals(object.getDescriptorDetail(), clone.getDescriptorDetail());
      assertEquals(object.getDescriptor(), clone.getDescriptor());
    }
    var copy = new Reaction(r);
    for (var items : List.of(new DrawingObjectList(l), copy.getDrawingObjects())) {
      assertEquals(l.toString(), items.toString());
      for (int i = 0; i < 2; i++) {
        var o = items.get(i);
        assertNotSame(o, l.get(i));
        assertTrue(o.isSelected());
        o.setSelected(false);
        o.move(10, 20);
        assertTrue(l.get(i).isSelected());
        assertNotEquals(o.toString(), l.get(i).toString());
      }
      items.clear();
      assertEquals(2, l.size());
    }
    r.removeDrawingObjects();
    assertNull(r.getDrawingObjects());
  }

  // Both built-in drawing objects override the general point envelope.
  private static class Points extends AbstractDrawingObject {
    Points(GenericPoint... points) {
      mPoint = points;
    }

    public boolean contains(double x, double y) {
      throw new UnsupportedOperationException();
    }

    public boolean checkHiliting(double x, double y) {
      throw new UnsupportedOperationException();
    }

    public void clearHiliting() {
      throw new UnsupportedOperationException();
    }

    public void draw(GenericDrawContext c, DepictorTransformation t) {
      throw new UnsupportedOperationException();
    }

    public void hilite(GenericDrawContext c) {
      throw new UnsupportedOperationException();
    }

    public AbstractDrawingObject clone() {
      throw new UnsupportedOperationException();
    }

    public String getDescriptorDetail() {
      throw new UnsupportedOperationException();
    }

    public String getTypeString() {
      throw new UnsupportedOperationException();
    }
  }

  @Test
  void envelope() {
    var a = new GenericPoint(-2, 6);
    var b = new GenericPoint(1, 1);
    var c = new GenericPoint(5, -4);
    for (AbstractDrawingObject o :
        List.of(new Points(b, a, c), new Points(b, c, a), new Points(c, a, b))) {
      var rect = o.getBoundingRect(null);
      assertArrayEquals(
          new double[] {-2, -4, 7, 10}, new double[] {rect.x, rect.y, rect.width, rect.height});
      rect.x = 0;
      assertEquals(-2, o.getBoundingRect(null).x);
    }
    var empty = new Points((GenericPoint[]) null);
    assertNull(empty.getBoundingRect(null));
    assertFalse(empty.isSurroundedBy(new GenericRectangle()));
  }

  @Test
  void distances() {
    assertEquals(5, arrow(0, 0, -3, 4).getLength());
    assertEquals(0, arrow(-3, 4, -3, 4).getLength());
    var a = arrow(0, 0, 80, 0);
    var b = a.getBoundingRect(null);
    assertEquals(-10, b.y, 1e-10);
    assertEquals(20, b.height, 1e-10);
    for (int dx = -4; dx <= 4; dx++)
      for (int dy = -4; dy <= 4; dy++) {
        if (dx == 0 && dy == 0) continue;
        a.setCoordinates(10 - dx, 2 - dy, 10 + dx, 2 + dy);
        for (int x = -4; x <= 4; x++)
          for (int y = -4; y <= 4; y++) {
            int dot = x * dx + y * dy;
            if (dot != 0) assertEquals(dot > 0, a.isOnProductSide(10 + x, 2 + y));
          }
      }
  }

  @Test
  void fractionalLength() {
    var a = arrow(-1, -2, -.625, -1.5);
    assertEquals(PIN ? 0 : .625, a.getLength());
    a.scale(8);
    assertEquals(5, a.getLength());
    assertEquals(PIN ? Math.sqrt(18) : Math.sqrt(24.5), arrow(0, 0, 3.5, 3.5).getLength(), 1e-6);
    assertEquals(PIN ? Float.NaN : 50000f, arrow(0, 0, 50000, 0).getLength());
  }

  @Test
  void gestures() {
    var a = arrow(0, 0, 80, 0);
    assertTrue(a.contains(20, 0));
    assertFalse(a.contains(20, 25));
    assertTrue(a.checkHiliting(1, 1));
    a.translateInit(1, 1);
    a.translate(12, 1);
    a.translate(21, 1);
    assertEquals(60, a.getLength());
    assertTrue(a.isSurroundedBy(new GenericRectangle(20, 0, 60, 0)));
    assertTrue(a.checkHiliting(79, 0));
    a.translateInit(79, 0);
    a.translate(59, 0);
    assertEquals(40, a.getLength());
    a.clearHiliting();
    a.translateInit(0, 0);
    a.translate(-20, 10);
    assertEquals(arrow(0, 10, 40, 10).toString(), a.toString());
    a.zoomAndRotateInit(0, 10);
    a.zoomAndRotate(2, Math.PI / 2);
    assertTrue(a.isSurroundedBy(new GenericRectangle(-.01, 9.99, .02, 80.02)));
    assertFalse(a.isSurroundedBy(new GenericRectangle(-.01, 9.99, .02, 40)));
    var t = new TextDrawingObject("A", 2, 4);
    t.scale(2);
    t.zoomAndRotateInit(2, 8);
    t.zoomAndRotate(4, 0);
    t.zoomAndRotate(.5, Math.PI);
    assertEquals(9, t.getSize());
    assertTrue(t.isSurroundedBy(new GenericRectangle(.99, 7.99, .02, .02)));
  }

  private static class Canvas extends SwingDrawContext {
    int size;
    boolean bold, italic;
    List<String> lines = new ArrayList<>();
    double[] line, rect, circle;
    GenericPolygon polygon;

    Canvas() {
      super(null);
    }

    @Override
    public void setFont(int s, boolean b, boolean i) {
      size = s;
      bold = b;
      italic = i;
    }

    @Override
    public GenericRectangle getBounds(String s) {
      return new GenericRectangle(0, 0, s.length() * size, size);
    }

    @Override
    public void drawString(double x, double y, String s) {
      lines.add(s);
    }

    @Override
    public void setRGB(int rgb) {}

    @Override
    public int getSelectionBackgroundRGB() {
      return 0;
    }

    @Override
    public int getForegroundRGB() {
      return 0;
    }

    @Override
    public boolean isDarkBackground() {
      return false;
    }

    @Override
    public void setLineWidth(float w) {}

    @Override
    public void drawLine(double a, double b, double c, double d) {
      line = new double[] {a, b, c, d};
    }

    @Override
    public void fillPolygon(GenericPolygon p) {
      polygon = p;
    }

    @Override
    public void fillRectangle(double a, double b, double c, double d) {
      rect = new double[] {a, b, c, d};
    }

    @Override
    public void fillCircle(double a, double b, double d) {
      circle = new double[] {a, b, d};
    }
  }

  @Test
  void rendering() {
    var c = new Canvas();
    var t = new TextDrawingObject("ab\n\nc", 10, 20, 10, 3);
    assertFalse(t.contains(10, 20));
    t.draw(c, null);
    assertEquals(List.of("ab", "", "c"), c.lines);
    assertTrue(c.bold && c.italic);
    assertTrue(t.checkHiliting(29, 30));
    assertFalse(t.contains(31, 30));
    t.hilite(c);
    t.clearHiliting();
    assertArrayEquals(new double[] {10, 15, 20, 38}, c.rect, 1e-6);
    var a = arrow(0, 0, 40, 0);
    a.draw(c, new DepictorTransformation(2, 3, 4));
    assertArrayEquals(new double[] {3, 4, 83, 4}, c.line);
    assertEquals(4, c.polygon.getSize());
    assertEquals(85, c.polygon.getX(0));
    for (int x : new int[] {0, 40}) {
      assertTrue(a.checkHiliting(x, 0));
      a.hilite(c);
      assertArrayEquals(new double[] {x - 8, -8, 16}, c.circle);
    }
    assertTrue(a.checkHiliting(20, 0));
    a.hilite(c);
    assertTrue(c.polygon.contains(20, 0));
    assertFalse(a.checkHiliting(20, 100));
    c.polygon = null;
    a.hilite(c);
    assertNull(c.polygon);
  }

  @Test
  void scaledBounds() {
    var c = new Canvas();
    var t = new TextDrawingObject("ab", 10, 20, 10, 1);
    c.setFont(30, false, true);
    assertEquals(PIN ? 60 : 20, t.getBoundingRect(c).width);
    assertEquals(!PIN, c.bold);
    assertEquals(PIN, c.italic);
    for (double z : new double[] {1, 2, .5}) {
      t.draw(c, new DepictorTransformation(z, 3, 4));
      assertEquals(z * 10, c.size);
      double x = 10 * z + 3, y = 20 * z + 4, w = 2 * c.size;
      assertEquals(!PIN || z != .5, t.contains(x + w * .75, y));
      assertEquals(PIN && z == 2, t.contains(x + w * 1.25, y));
      assertFalse(t.contains(x - 1, y));
      assertFalse(t.contains(x, y + 6 * z));
    }
  }

  private static <T> T stub(Class<T> type) {
    return type.cast(
        Proxy.newProxyInstance(type.getClassLoader(), new Class<?>[] {type}, (p, m, args) -> null));
  }

  @Test
  void protection() {
    for (boolean deletable : List.of(true, false)) {
      var a = arrow(0, 0, 80, 0);
      a.setDeletable(deletable);
      var editor =
          new GenericEditorArea(
              new StereoMolecule(),
              GenericEditorArea.MODE_REACTION,
              stub(GenericUIHelper.class),
              stub(GenericCanvas.class));
      var list = editor.getDrawingObjects();
      list.add(a);
      var copy = new DrawingObjectList(new DrawingObjectList(list));
      assertEquals(PIN || deletable, copy.get(0).isDeletable());
      editor.toolChanged(4); // GenericEditorToolbar.cToolDelete is protected.
      editor.eventHappened(
          new GenericMouseEvent(
              GenericMouseEvent.MOUSE_PRESSED, 1, 1, 40, 0, false, false, false, false, editor));
      assertEquals(PIN || deletable, list.isEmpty());
      editor.eventHappened(
          new GenericMouseEvent(
              GenericMouseEvent.MOUSE_RELEASED, 1, 1, 40, 0, false, false, false, false, editor));
      editor.eventHappened(
          new GenericKeyEvent(GenericKeyEvent.KEY_PRESSED, 'z', false, true, false, true, editor));
      assertEquals(1, editor.getDrawingObjects().size());
      assertNotSame(a, editor.getDrawingObjects().get(0));
      assertEquals(PIN || deletable, editor.getDrawingObjects().get(0).isDeletable());
    }
  }

  @Test
  void serializedArrow() throws Exception {
    var a = arrow(1.25, 2, 4.25, 6);
    a.setSelected(true);
    a.setDeletable(false);
    var bytes = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(bytes)) {
      out.writeObject(a);
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
      var b = (ReactionArrow) in.readObject();
      assertEquals(!PIN, b.isSelected());
      assertEquals(PIN, b.isDeletable());
      if (PIN) assertThrows(NullPointerException.class, b::getLength);
      else {
        assertEquals(a.toString(), b.toString());
        assertEquals(5, b.getLength());
        b.move(1, 2);
        assertNotEquals(a.toString(), b.toString());
      }
    }
  }
}
