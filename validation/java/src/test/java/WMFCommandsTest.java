import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.wmf.*;
import java.awt.*;
import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.*;
import java.util.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class WMFCommandsTest {
  private static final boolean PIN = true;

  private record Op(int code, int[] p) {
    void check(int... expected) {
      assertArrayEquals(expected, p, Integer.toHexString(code));
    }

    void prefix(int... expected) {
      assertTrue(p.length >= expected.length);
      assertArrayEquals(expected, Arrays.copyOf(p, expected.length));
    }
  }

  private static List<Op> read(WMF file) throws IOException {
    var out = new ByteArrayOutputStream();
    file.writeWMF(out);
    var buf = ByteBuffer.wrap(out.toByteArray()).order(ByteOrder.LITTLE_ENDIAN);
    assertEquals(buf.capacity(), buf.getInt(6) * 2);
    buf.position(18);
    var list = new ArrayList<Op>();
    while (buf.hasRemaining()) {
      int n = buf.getInt() - 3;
      int code = Short.toUnsignedInt(buf.getShort());
      assertTrue(n >= 0 && 2 * n <= buf.remaining());
      int[] words = new int[n];
      for (int j = 0; j < n; j++) words[j] = buf.getShort();
      list.add(new Op(code, words));
    }
    assertEquals(0, list.getLast().code);
    return list;
  }

  private static List<Op> all(List<Op> ops, int code) {
    return ops.stream().filter(o -> o.code == code).toList();
  }

  private static Op single(List<Op> ops, int code) {
    var l = all(ops, code);
    assertEquals(1, l.size(), Integer.toHexString(code));
    return l.getFirst();
  }

  private static Polygon wedge() {
    return new Polygon(new int[] {-7, 25, 25}, new int[] {4, 0, 8}, 3);
  }

  private static Polygon arrow() {
    return new Polygon(new int[] {40, 32, 34, 32}, new int[] {4, 0, 4, 8}, 4);
  }

  @Test
  void scheme() throws IOException {
    WMF f = new WMF();
    f.setMapMode(8);
    f.setWindowOrg(-12, -10);
    f.setWindowExt(260, 160);
    f.setViewportExt(520, 320);
    f.setBKMode(1);
    f.setBKColor(Color.WHITE);
    f.setPolyFillMode(2);
    f.setROP2(13);
    f.setStretchBltMode(3);
    f.intersectClipRect(-10, -9, 245, 145);
    int pen = f.createPenIndirect(0, 2, Color.RED), brush = f.createBrushIndirect(0, Color.BLUE, 0);
    f.selectObject(pen);
    f.selectObject(brush);
    f.setPixel(-7, 4, Color.RED);
    f.polypolygon(new Polygon[] {wedge(), arrow()});
    f.polygon(wedge().xpoints, wedge().ypoints, 3);
    f.polyline(new int[] {-7, -5, 3, 11}, new int[] {4, 18, 12, 18}, 4);
    f.moveTo(26, 4);
    f.lineTo(34, 4);
    f.ellipse(-9, 2, -5, 6);
    f.rectangle(42, 1, 49, 7);
    f.roundRect(50, -2, 66, 10, 6, 4);
    f.arc(52, 0, 60, 8, 60, 4, 56, 0);
    f.pie(52, 0, 60, 8, 56, 0, 60, 4);
    f.setClipRgn();
    int other = f.createPenIndirect(0, 1, Color.BLACK);
    f.selectObject(other);
    f.deleteObject(pen);
    var ops = read(f);
    single(ops, 0x103).check(8);
    single(ops, 0x20b).check(-10, -12);
    single(ops, 0x20c).check(160, 260);
    single(ops, 0x20e).check(320, 520);
    single(ops, 0x102).check(1);
    single(ops, 0x201).check(-1, 255);
    single(ops, 0x106).check(2);
    single(ops, 0x104).check(13);
    single(ops, 0x107).check(3);
    single(ops, 0x416).check(145, 245, -9, -10);
    single(ops, 0x12c).check(0);
    all(ops, 0x2fa).getFirst().check(0, 2, 0, 255, 0);
    single(ops, 0x2fc).check(0, 0, 255, 0);
    assertEquals(List.of(0, 1, 2), all(ops, 0x12d).stream().map(o -> o.p[0]).toList());
    single(ops, 0x1f0).check(0);
    single(ops, 0x41f).check(255, 0, 4, -7);
    single(ops, 0x538).check(2, 3, 4, -7, 4, 25, 0, 25, 8, 40, 4, 32, 0, 34, 4, 32, 8);
    single(ops, 0x324).check(3, -7, 4, 25, 0, 25, 8);
    single(ops, 0x325).check(4, -7, 4, -5, 18, 3, 12, 11, 18);
    single(ops, 0x214).check(4, 26);
    single(ops, 0x213).check(4, 34);
    single(ops, 0x418).check(6, -5, 2, -9);
    single(ops, 0x41b).check(7, 49, 1, 42);
    single(ops, 0x61c).check(4, 6, 10, 66, -2, 50);
    single(ops, 0x817).check(0, 56, 4, 60, 8, 60, 0, 52);
    single(ops, 0x81a).check(4, 60, 0, 56, 8, 60, 0, 52);
  }

  @Test
  void atomLabel() throws IOException {
    WMF writer = new WMF();
    MetaFile f = writer;
    f.setMapMode(8);
    f.setBKMode(1);
    f.setPolyFillMode(1);
    f.setROP2(13);
    f.setStretchBltMode(3);
    assertEquals("Arial", f.translateFontName("Helvetica"));
    assertEquals("Arial", writer.translateFontName("Helvetica"));
    Font bold = new Font("Helvetica", Font.BOLD | Font.ITALIC, 17);
    int a = f.createFont(bold, 900, true, false);
    f.selectObject(a);
    f.setTextAlign(24);
    f.setTextCharacterExtra(2);
    f.setTextColor(Color.BLUE);
    f.textOut(-2, 5, "13C");
    int b =
        f.createFont(
            -12, 0, 0, 0, 400, false, false, true, (byte) 0, (byte) 0, (byte) 0, (byte) 0, (byte) 0,
            "CO");
    f.selectObject(b);
    writer.setTextAlign(0);
    writer.setTextCharacterExtra(0);
    writer.setTextColor(Color.RED);
    writer.textOut(10, 16, "O");
    writer.createFont(bold, 900, true, false);
    writer.createFont(
        -12, 0, 0, 0, 400, false, false, true, (byte) 0, (byte) 0, (byte) 0, (byte) 0, (byte) 0,
        "CO");
    f.escape(15, new byte[] {'C', '=', 'O'});
    var ops = read(writer);
    single(ops, 0x103).check(8);
    single(ops, 0x102).check(1);
    single(ops, 0x106).check(1);
    single(ops, 0x104).check(13);
    single(ops, 0x107).check(3);
    var fonts = all(ops, 0x2fb);
    assertEquals(4, fonts.size());
    for (int k : new int[] {0, 2}) {
      fonts.get(k).check(-17, 0, 900, 0, 700, 257, 0, 0, 0, 0x7241, 0x6169, 108);
      fonts.get(k + 1).check(-12, 0, 0, 0, 400, 0, 1, 0, 0, 0x4f43, 0);
    }
    all(ops, 0x12e).getFirst().check(24);
    all(ops, 0x12e).getLast().check(0);
    all(ops, 0x108).getFirst().check(2);
    all(ops, 0x108).getLast().check(0);
    all(ops, 0x209).getFirst().check(0, 255);
    all(ops, 0x209).getLast().check(255, 0);
    all(ops, 0x521).getFirst().check(3, 0x3331, 67, 5, -2);
    all(ops, 0x521).getLast().check(1, 79, 16, 10);
    single(ops, 0x626).check(15, 3, 0x3d43, 79);
  }

  @Test
  void swatch() throws IOException {
    WMF writer = new WMF();
    MetaFile f = writer;
    int[] samples = {0xff0000, 0xff};
    f.selectObject(f.createPatternBrush(samples, 2, 1));
    f.stretchBlt(5, 7, 10, 6, 0, 0, 2, 1, 0xcc0020, samples, 2, 1);
    var ops = read(writer);
    single(ops, 0xb41).prefix(32, 204, 1, 2, 0, 0, 6, 10, 7, 5);
    int[] tile = single(ops, 0x142).p, blt = single(ops, 0xb41).p;
    assertArrayEquals(
        Arrays.copyOfRange(tile, 2, tile.length), Arrays.copyOfRange(blt, 10, blt.length));
    assertArrayEquals(new int[] {0, -1, 0, 0}, Arrays.copyOfRange(tile, 22, tile.length));
  }

  private static WMFGraphics graphics(WMF file) {
    return new WMFGraphics(file, 300, 200, Color.BLACK, Color.WHITE);
  }

  @Test
  void patternedWedge() throws IOException {
    var file = new WMF();
    var g = graphics(file);
    g.setSize(400, 240);
    g.setPenStyle(1);
    assertEquals(1, g.getPenStyle());
    g.setPolyFillMode(2);
    g.setPenWidth(1);
    var font = new Font("Helvetica", Font.BOLD, 18);
    g.setFont(font);
    g.setFontEscapement(900);
    assertEquals(font, g.getFont());
    assertEquals(font, g.getFontMetrics(font).getFont());
    g.drawString("Cl", 2, 9);
    BufferedImage img = new BufferedImage(2, 1, BufferedImage.TYPE_INT_RGB);
    img.setRGB(0, 0, Color.RED.getRGB());
    img.setRGB(1, 0, Color.BLUE.getRGB());
    g.setBrushPattern(img);
    g.setBrushFillStyle(3);
    g.GDIPolyPolygon(new Polygon[] {wedge(), arrow()});
    g.drawPolyline(new int[] {-7, -5, 3}, new int[] {4, 18, 12}, 3);
    assertTrue(g.drawImage(img, 2, 5, null));
    assertTrue(g.drawImage(img, 7, 11, Color.WHITE, null));
    assertTrue(g.drawImage(img, 9, 17, 8, 3, null));
    assertTrue(g.drawImage(img, 12, 19, 6, 2, Color.WHITE, null));
    g.dispose();
    var ops = read(file);
    all(ops, 0x20c).getLast().check(240, 400);
    all(ops, 0x106).getLast().check(2);
    all(ops, 0x2fa).getLast().check(1, 1, 0, 0, 0);
    all(ops, 0x2fb).getLast().prefix(-18, 0, 900, 0, 700);
    single(ops, 0x521).check(2, 0x6c43, 9, 2);
    single(ops, 0x538).check(2, 3, 4, -7, 4, 25, 0, 25, 8, 40, 4, 32, 0, 34, 4, 32, 8);
    single(ops, 0x325).check(3, -7, 4, -5, 18, 3, 12);
    single(ops, 0x41f).check(0, 0, 12, 3);
    var images = all(ops, 0xb41);
    assertEquals(4, images.size());
    images.get(2).prefix(32, 204, 1, 2, 0, 0, 3, 8, 17, 9);
    images.get(3).prefix(32, 204, 1, 2, 0, 0, 2, 6, 19, 12);
    images.get(0).prefix(32, 204, 1, 2, 0, 0, 1, 2, 5, 2);
    images.get(1).prefix(32, 204, 1, 2, 0, 0, 1, 2, 11, 7);
    int[] tile = single(ops, 0x142).p;
    for (Op image : images)
      assertArrayEquals(
          Arrays.copyOfRange(tile, 2, tile.length),
          Arrays.copyOfRange(image.p, 10, image.p.length));
  }

  @Test
  void selectedHandles() throws IOException {
    var f = new WMF();
    var g = graphics(f);
    g.setColor(Color.BLUE);
    int pen = g.setGDIPen();
    int font = g.setGDIFont();
    int solid = g.setGDIFillBrush();
    g.drawString("N", 3, 4);
    int outline = g.setGDIHollowBrush();
    g.drawOval(1, 2, 6, 8);
    g.deleteHandles();
    g.createHandles();
    g.drawString("H", 6, 4);
    g.dispose();
    var ops = read(f);
    int n = ops.indexOf(all(ops, 0x521).getFirst());
    List<Op> selected = all(ops.subList(0, n), 0x12d);
    assertEquals(
        List.of(pen, font, solid),
        selected.subList(selected.size() - 3, selected.size()).stream().map(o -> o.p[0]).toList());
    int oval = ops.indexOf(single(ops, 0x418));
    single(ops, 0x418).check(11, 8, 2, 1);
    all(ops.subList(n, oval), 0x12d).getLast().check(outline);
    assertEquals(
        List.of(pen, outline, font),
        all(ops.subList(oval, ops.size()), 0x1f0).stream().map(o -> o.p[0]).toList());
    all(ops, 0x521).getLast().check(1, 72, 4, 6);
  }

  private record Text(int x, int y, int red, int fontHeight, int penRed) {}

  // All extents in the graphics-copy controls use a one-to-one window/viewport scale.
  private static List<Text> labels(List<Op> ops) {
    int x = 0, y = 0, red = -1, height = 0, pen = -1;
    var table = new HashMap<Integer, Op>();
    var result = new ArrayList<Text>();
    for (Op o : ops) {
      int[] p = o.p;
      switch (o.code) {
        case 0x2fa, 0x2fb, 0x2fc -> {
          int slot = 0;
          while (table.containsKey(slot)) slot++;
          table.put(slot, o);
        }
        case 0x1f0 -> assertNotNull(table.remove(p[0]));
        case 0x12d -> {
          var selected = table.get(p[0]);
          if (selected.code == 0x2fb) height = selected.p[0];
          if (selected.code == 0x2fa) pen = selected.p[3] & 255;
        }
        case 0x20b -> {
          x = p[1];
          y = p[0];
        }
        case 0x209 -> red = p[0] & 255;
        case 0x521 ->
            result.add(new Text(p[p.length - 1] - x, p[p.length - 2] - y, red, height, pen));
      }
    }
    return result;
  }

  @Test
  void copiedLabels() throws IOException {
    for (boolean early : List.of(false, true)) {
      var f = new WMF();
      var g = graphics(f);
      g.translate(10, 20);
      g.drawString("CO", 1, 1);
      var child = (WMFGraphics) g.create();
      child.translate(30, 40);
      child.setColor(Color.RED);
      child.setFont(new Font("Helvetica", Font.PLAIN, 16));
      child.drawString("O", 1, 1);
      if (early) child.dispose();
      g.drawString("CO", 1, 1);
      if (!early) child.dispose();
      g.dispose();
      var parent = new Text(11, 21, 0, -12, 0);
      var oxygen = new Text(41, 61, 255, -16, 255);
      var observed = early ? oxygen : new Text(21, 41, 255, -12, 0);
      assertEquals(List.of(parent, oxygen, PIN ? observed : parent), labels(read(f)));
    }
  }

  @Test
  void copiedClip() throws IOException {
    var f = new WMF();
    var g = graphics(f);
    g.setClip(3, 5, 100, 90);
    var c = (WMFGraphics) g.create();
    c.translate(7, 11);
    assertEquals(
        PIN ? new Rectangle(3, 5, 100, 90) : new Rectangle(-4, -6, 100, 90), c.getClipBounds());
    c.setClip(8, 9, 20, 30);
    c.drawString("O", 10, 13);
    c.dispose();
    assertEquals(new Rectangle(3, 5, 100, 90), g.getClipBounds());
    g.drawString("N", 35, 37);
    g.dispose();
    var ops = read(f);
    var rect = all(ops, 0x416).getLast();
    if (PIN) rect.check(40, 29, 9, 8);
    else rect.check(96, 104, 5, 3);
  }

  @Test
  void nestedCopies() throws IOException {
    var f = new WMF();
    var g = graphics(f);
    var c = (WMFGraphics) g.create();
    c.translate(8, 5);
    c.setColor(Color.RED);
    var d = (WMFGraphics) c.create();
    d.translate(-3, 4);
    d.setColor(Color.BLACK);
    d.drawString("C", 10, 20);
    c.drawString("O", 10, 20);
    g.drawString("C", 10, 20);
    d.drawString("C", 10, 20);
    d.dispose();
    c.dispose();
    g.drawString("C", 10, 20);
    g.dispose();
    var central = new Text(10, 20, 0, -12, 0);
    var terminal = new Text(15, 29, 0, -12, 0);
    assertEquals(
        PIN
            ? List.of(
                terminal,
                new Text(26, 30, 0, -12, 255),
                central,
                new Text(20, 38, 0, -12, 0),
                new Text(20, 38, 0, -12, 0))
            : List.of(terminal, new Text(18, 25, 255, -12, 255), central, terminal, central),
        labels(read(f)));
  }

  @Test
  void secondSheet() throws IOException {
    var first = new WMF();
    var second = new WMF();
    var g = graphics(first);
    g.drawString("C", 2, 3);
    g.setWMF(second, 100, 80);
    g.drawString("O", 7, 11);
    g.dispose();
    single(read(first), 0x521).check(1, 67, 3, 2);
    var records = read(second);
    single(records, 0x20c).check(80, 100);
    single(records, 0x521).check(1, 79, 11, 7);
  }

  @Test
  void atomGlyphAndBonds() throws IOException {
    WMF f = new WMF();
    var g = new WMFGraphics2D(f, 300, 200, null, null);
    Font font = new Font("Dialog", Font.PLAIN, 16);
    g.setFont(font);
    assertEquals(font, g.getFontMetrics(font).getFont());
    g.drawString("Cl", 18f, 22f);
    g.draw(new Line2D.Float(42, 17, 66, 17));
    g.fill(new Polygon(new int[] {66, 90, 90}, new int[] {17, 13, 21}, 3));
    var glyph = font.createGlyphVector(g.getFontRenderContext(), "N");
    g.drawGlyphVector(glyph, 94, 20);
    g.dispose();
    var ops = read(f);
    single(ops, 0x521).check(2, 0x6c43, 22, 18);
    single(ops, 0x325).check(2, 42, 17, 66, 17);
    var fills = all(ops, 0x538);
    assertEquals(2, fills.size());
    // A filled polygon closes implicitly. The three corners are stored once.
    fills.getFirst().check(1, 3, 66, 17, 90, 13, 90, 21);
    // A glyph and its explicit outline must describe identical polygons on this JVM.
    WMF other = new WMF();
    var ref = new WMFGraphics2D(other, 300, 200, null, null);
    ref.fill(glyph.getOutline(94, 20));
    ref.dispose();
    assertArrayEquals(single(read(other), 0x538).p, fills.getLast().p);
  }

  @Test
  void defaultRendering() throws IOException {
    BufferedImage img = new BufferedImage(2, 1, BufferedImage.TYPE_INT_RGB);
    img.setRGB(0, 0, Color.RED.getRGB());
    img.setRGB(1, 0, Color.BLUE.getRGB());
    var type = java.awt.image.renderable.RenderableImage.class;
    var source =
        type.cast(
            java.lang.reflect.Proxy.newProxyInstance(
                type.getClassLoader(),
                new Class[] {type},
                (proxy, method, args) -> {
                  assertEquals("createDefaultRendering", method.getName());
                  return img;
                }));
    WMF f = new WMF();
    var g = new WMFGraphics2D(f, 300, 200, null, null);
    g.drawRenderableImage(source, AffineTransform.getTranslateInstance(9, 13));
    assertTrue(g.getTransform().isIdentity());
    g.dispose();
    var blt = single(read(f), 0xb41);
    blt.prefix(32, 204, 1, 2, 0, 0, 1, 2, 13, 9);
    assertArrayEquals(new int[] {0, -1, 0, 0}, Arrays.copyOfRange(blt.p, 30, blt.p.length));
  }

  // Record the adapter's unsupported operations separately from drawing contracts.
  @Test
  void unsupportedModes() throws IOException {
    for (boolean java2d : List.of(false, true)) {
      List<List<Op>> files = new ArrayList<>();
      for (boolean request : List.of(false, true)) {
        WMF f = new WMF();
        if (java2d) {
          var g = new WMFGraphics2D(f, 200, 100, null, null);
          g.drawString("N", 0, 8);
          if (request) {
            g.setXORMode(Color.RED);
            g.copyArea(0, 0, 1, 1, 1, 2);
            g.setPaintMode();
          }
          g.drawString("O", 20, 8);
          g.dispose();
        } else {
          var g = graphics(f);
          g.drawString("N", 0, 8);
          if (request) {
            g.setXORMode(Color.RED);
            g.copyArea(0, 0, 1, 1, 1, 2);
            g.setPaintMode();
            g.drawString(new java.text.AttributedString("C").getIterator(), 10, 8);
          }
          g.drawString("O", 20, 8);
          g.dispose();
        }
        var ops = read(f);
        assertEquals(2, all(ops, 0x521).size());
        files.add(ops);
      }
      var baseline = files.getFirst();
      var actual = files.getLast();
      assertEquals(baseline.size(), actual.size());
      for (int i = 0; i < baseline.size(); i++) {
        assertEquals(baseline.get(i).code, actual.get(i).code);
        actual.get(i).check(baseline.get(i).p);
      }
    }
  }
}
