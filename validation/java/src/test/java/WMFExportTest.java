import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.generic.GenericRectangle;
import com.actelion.research.gui.wmf.*;
import java.awt.*;
import java.awt.geom.AffineTransform;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.text.AttributedCharacterIterator;
import java.text.AttributedString;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

class WMFExportTest {
  private static final boolean PIN = true;

  private static byte[] bytes(WMF w) throws IOException {
    ByteArrayOutputStream out = new ByteArrayOutputStream();
    w.writeWMF(out);
    return out.toByteArray();
  }

  // Independent reader for small standard (non-placeable) MS-WMF files. Use literal
  // function numbers and verify lengths in words before inspecting any payload.
  private record Op(int function, byte[] data) {
    int[] words() {
      ShortBuffer shorts = ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN).asShortBuffer();
      int[] result = new int[shorts.remaining()];
      for (int i = 0; i < result.length; i++) result[i] = shorts.get();
      return result;
    }

    void expect(int... signedWords) {
      assertArrayEquals(signedWords, words(), Integer.toHexString(function));
    }
  }

  private static List<Op> decode(byte[] blob, int eofCount) {
    ByteBuffer b = ByteBuffer.wrap(blob).order(ByteOrder.LITTLE_ENDIAN);
    assertEquals(1, b.getShort());
    assertEquals(9, b.getShort());
    assertEquals(0x300, b.getShort());
    assertEquals(blob.length, 2 * b.getInt());
    int handles = Short.toUnsignedInt(b.getShort());
    int max = b.getInt();
    assertEquals(0, b.getShort());
    int largest = 0, end = 0;
    List<Op> result = new ArrayList<>();
    java.util.BitSet live = new java.util.BitSet();
    while (b.hasRemaining()) {
      assertTrue(b.remaining() >= 6);
      int size = b.getInt();
      assertTrue(size >= 3 && size <= 2 + b.remaining() / 2);
      largest = Math.max(largest, size);
      int code = Short.toUnsignedInt(b.getShort());
      byte[] payload = new byte[2 * (size - 3)];
      b.get(payload);
      Op op = new Op(code, payload);
      switch (code) {
        case 0 -> {
          assertEquals(3, size);
          end++;
        }
        case 0x2fa, 0x2fb, 0x2fc, 0x142 -> {
          int slot = live.nextClearBit(0);
          assertTrue(slot < handles);
          live.set(slot);
        }
        case 0x12d, 0x1f0 -> {
          assertEquals(4, size);
          int slot = op.words()[0];
          assertTrue(live.get(slot));
          if (code == 0x1f0) live.clear(slot);
        }
      }
      result.add(op);
    }
    assertEquals(max, largest);
    assertEquals(0, result.getLast().function);
    assertEquals(eofCount, end);
    return result;
  }

  private static List<Op> records(WMF f) throws IOException {
    return decode(bytes(f), 1);
  }

  private static List<Op> all(List<Op> ops, int code) {
    return ops.stream().filter(o -> o.function == code).toList();
  }

  private static Op one(List<Op> ops, int code) {
    List<Op> selected = all(ops, code);
    assertEquals(1, selected.size(), Integer.toHexString(code));
    return selected.getFirst();
  }

  @Test
  void framingRejectsCorruption() throws IOException {
    WMF w = new WMF();
    assertEquals(1, records(w).size());
    w = new WMF();
    w.moveTo(4, -8);
    byte[] blob = bytes(w);
    assertEquals(34, blob.length);
    decode(blob, 1);
    for (int i : new int[] {0, 2, 4, 6, 12, 16, 18, 32}) {
      byte[] bad = blob.clone();
      bad[i] ^= 1;
      assertThrows(AssertionError.class, () -> decode(bad, 1));
    }
    assertThrows(AssertionError.class, () -> decode(Arrays.copyOf(blob, 32), 1));
  }

  @Test
  void repeatWrite() throws IOException {
    for (boolean populated : new boolean[] {false, true}) {
      WMF w = new WMF();
      if (populated) w.moveTo(1, 3);
      byte[] first = bytes(w), second = bytes(w);
      decode(first, 1);
      decode(second, PIN ? 2 : 1);
      assertEquals(!PIN, Arrays.equals(first, second));
      w.lineTo(9, 2);
      List<Op> third = decode(bytes(w), PIN ? 3 : 1);
      one(third, 0x213).expect(2, 9);
      assertEquals(PIN, third.indexOf(one(third, 0x213)) > third.indexOf(all(third, 0).getFirst()));
    }
  }

  @Test
  void handleReuseAndColorOrder() throws IOException {
    WMF file = new WMF();
    MetaFile m = file;
    Color c = new Color(0x12, 0xa4, 0xe6);
    int pen = m.createPenIndirect(0, 3, c);
    int brush = m.createBrushIndirect(0, c, 0);
    assertEquals(0, pen);
    assertEquals(1, brush);
    m.deleteObject(pen);
    assertThrows(IndexOutOfBoundsException.class, () -> m.selectObject(pen));
    assertThrows(IndexOutOfBoundsException.class, () -> m.deleteObject(pen));
    assertEquals(pen, m.createPenIndirect(1, 1, Color.BLUE));
    m.selectObject(pen);
    m.selectObject(brush);
    m.setPixel(-5, 29, c);
    m.setTextColor(c);
    m.setBKColor(c);
    List<Op> ops = records(file);
    all(ops, 0x2fa).getFirst().expect(0, 3, 0, (short) 0xa412, 0xe6);
    all(ops, 0x2fa).getLast().expect(1, 1, 0, 0, 255);
    one(ops, 0x2fc).expect(0, (short) 0xa412, 0xe6, 0);
    one(ops, 0x41f).expect((short) 0xa412, 0xe6, 29, -5);
    for (int code : new int[] {0x209, 0x201}) one(ops, code).expect((short) 0xa412, 0xe6);
  }

  @Test
  void coordinatesAndPointOrder() throws IOException {
    WMF file = new WMF();
    MetaFile m = file;
    m.setWindowOrg(2, -3);
    m.setWindowExt(4, 7);
    m.setViewportExt(9, 12);
    m.intersectClipRect(1, 2, 3, 4);
    m.setClipRgn();
    m.moveTo(-32768, 32767);
    m.lineTo(32767, -32768);
    m.arc(-2, 4, 63, 87, 3, 5, 11, 13);
    m.pie(-2, 4, 63, 87, 3, 5, 11, 13);
    m.ellipse(-2, 4, 63, 87);
    m.rectangle(-2, 4, 63, 87);
    m.roundRect(-2, 4, 63, 87, 7, 12);
    int[] x = {-7, 11, 19, 29}, y = {4, 9, -1, 77};
    m.polygon(x, y, 3);
    m.polyline(x, y, 2);
    m.polypolygon(new Polygon[] {new Polygon(x, y, 3), new Polygon(y, x, 4)});
    x[0] = 7;
    List<Op> ops = records(file);
    one(ops, 0x20b).expect(-3, 2);
    one(ops, 0x20c).expect(7, 4);
    one(ops, 0x20e).expect(12, 9);
    one(ops, 0x416).expect(4, 3, 2, 1);
    one(ops, 0x12c).expect(0);
    one(ops, 0x214).expect(32767, -32768);
    one(ops, 0x213).expect(-32768, 32767);
    for (int code : new int[] {0x817, 0x81a}) one(ops, code).expect(13, 11, 5, 3, 87, 63, 4, -2);
    for (int code : new int[] {0x418, 0x41b}) one(ops, code).expect(87, 63, 4, -2);
    one(ops, 0x61c).expect(12, 7, 87, 63, 4, -2);
    one(ops, 0x324).expect(3, -7, 4, 11, 9, 19, -1);
    one(ops, 0x325).expect(2, -7, 4, 11, 9);
    one(ops, 0x538).expect(2, 3, 4, -7, 4, 11, 9, 19, -1, 4, -7, 9, 11, -1, 19, 77, 29);
  }

  @Test
  void sketchCommentsAndLongLengths() throws IOException {
    for (int n : new int[] {1, 2, 3, 254, 255, 256, 65535}) {
      WMF w = new WMF();
      byte[] data = new byte[n];
      for (int i = 0; i < n; i++) data[i] = (byte) (0x80 + i);
      w.escape(15, data);
      byte[] copy = data.clone();
      Arrays.fill(data, (byte) 0);
      w.escape(15, copy);
      List<Op> comments = all(records(w), 0x626);
      assertEquals(2, comments.size());
      for (Op op : comments) {
        assertEquals(15, op.words()[0]);
        assertEquals(n, op.words()[1] & 65535);
        assertArrayEquals(copy, Arrays.copyOfRange(op.data, 4, 4 + n));
        assertEquals(4 + n + (n & 1), op.data.length);
        if (n % 2 == 1) assertEquals(0, op.data[4 + n]);
      }
    }
  }

  @Test
  void dibRowsAndChannels() throws IOException {
    int[] pixels = {0xab12c3, 0x345678, 0x789abc, 0xdef012};
    WMF w = new WMF();
    w.createPatternBrush(pixels, 2, 2);
    w.stretchBlt(3, 4, 5, 6, 0, 0, 2, 2, 0xcc0020, pixels, 2, 2);
    List<Op> ops = records(w);
    for (int code : new int[] {0x142, 0xb41}) {
      Op op = one(ops, code);
      int offset = code == 0x142 ? 4 : 20;
      ByteBuffer dib = ByteBuffer.wrap(op.data).order(ByteOrder.LITTLE_ENDIAN);
      if (code == 0xb41) {
        assertEquals(0xcc0020, dib.getInt());
        for (int field : new int[] {2, 2, 0, 0, 6, 5, 4, 3}) assertEquals(field, dib.getShort());
      }
      dib.position(offset);
      assertEquals(40, dib.getInt());
      assertEquals(2, dib.getInt());
      assertEquals(2, dib.getInt());
      assertEquals(1, dib.getShort());
      assertEquals(24, dib.getShort());
      assertEquals(0, dib.getInt());
      assertArrayEquals(
          java.util.HexFormat.of().parseHex("bc9a7812f0de0000c312ab7856340000"),
          Arrays.copyOfRange(op.data, offset + 40, op.data.length));
    }
  }

  private static void label(String s, byte[] expected) throws IOException {
    WMF w = new WMF();
    w.textOut(19, -4, s);
    Op op = one(records(w), 0x521);
    int n = s.length();
    assertEquals(n, op.words()[0]);
    assertEquals(6 + n + (n & 1), op.data.length);
    assertArrayEquals(expected, Arrays.copyOfRange(op.data, 2, 2 + n));
    assertEquals(-4, op.words()[op.words().length - 2]);
    assertEquals(19, op.words()[op.words().length - 1]);
  }

  @Test
  void labelControls() throws IOException {
    for (String s : List.of("C", "Cl", "OH2", "Aé", "1°C", "XY")) {
      label(s, s.getBytes(StandardCharsets.ISO_8859_1));
    }
    WMF file = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(file, 160, 90, null, null);
    g.setFont(new Font("Dialog", Font.BOLD, 12));
    g.translate(3, 6);
    g.scale(2, 2);
    g.drawString("Cl", 11, 19);
    g.dispose();
    List<Op> ops = records(file);
    one(ops, 0x521).expect(2, 0x6c43, 44, 25);
    assertTrue(all(ops, 0x2fb).stream().anyMatch(f -> f.words()[0] == -24 && f.words()[4] == 700));
  }

  @Test
  void highByteLabels() throws IOException {
    for (int first = 128; first <= 255; first++) {
      String s = "XY" + (char) first + "C";
      label(s, new byte[] {88, 89, (byte) first, (byte) (PIN ? 255 : 67)});
    }
  }

  @Test
  void fontNameBytes() throws IOException {
    WMF w = new WMF();
    w.createFont(
        -12, 0, 0, 0, 400, true, false, false, (byte) 0, (byte) 0, (byte) 0, (byte) 0, (byte) 0,
        "Élan");
    byte[] data = one(records(w), 0x2fb).data;
    assertArrayEquals(
        new byte[] {(byte) 201, (byte) (PIN ? 255 : 108), 97, 110, 0, 0},
        Arrays.copyOfRange(data, 18, data.length));
  }

  @Test
  void basicGraphicsState() throws IOException {
    WMF file = new WMF();
    WMFGraphics g = new WMFGraphics(file, 250, 120, Color.BLACK, Color.WHITE);
    assertEquals(Color.BLACK, g.getColor());
    assertEquals(Color.WHITE, g.getBackground());
    g.setBackground(Color.YELLOW);
    assertEquals(Color.YELLOW, g.getBackground());
    g.translate(3, 19);
    g.translate(-4, 7);
    g.setClip(1, 2, 30, 40);
    g.clipRect(5, 6, 32, 42);
    assertEquals(new Rectangle(5, 6, 26, 36), g.getClipBounds());
    g.setClip(null);
    assertNull(g.getClip());
    g.setColor(Color.RED);
    g.drawLine(1, 3, 7, 9);
    g.drawRect(1, 2, 3, 4);
    g.drawOval(4, 7, 15, 25);
    g.drawRoundRect(1, 2, 3, 4, 8, 9);
    g.drawPolygon(new int[] {1, 3, 10}, new int[] {2, 7, 5}, 3);
    g.drawString("N", 9, 11);
    g.dispose();
    List<Op> ops = records(file);
    all(ops, 0x20b).getLast().expect(-26, 1);
    one(ops, 0x20c).expect(120, 250);
    one(ops, 0x20e).expect(120, 250);
    one(ops, 0x214).expect(3, 1);
    one(ops, 0x213).expect(9, 7);
    one(ops, 0x41f).expect(255, 0, 9, 7);
    one(ops, 0x41b).expect(7, 5, 2, 1);
    one(ops, 0x418).expect(33, 20, 7, 4);
    one(ops, 0x61c).expect(9, 8, 7, 5, 2, 1);
    one(ops, 0x324).expect(3, 1, 2, 3, 7, 10, 5);
    one(ops, 0x521).expect(1, 78, 11, 9);
    all(ops, 0x209).getLast().expect(255, 0);
  }

  @Test
  void transformedGraphicsState() throws IOException {
    WMF file = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(file, 250, 120, null, null);
    assertEquals(Color.WHITE, g.getBackground());
    assertEquals(Color.BLACK, g.getPaint());
    assertTrue(g.isGDIFontDrawing());
    assertTrue(g.isGDIPenDrawing());
    assertTrue(g.isGDIPenWidthDrawing());
    g.setBackground(Color.CYAN);
    g.setColor(Color.BLUE);
    g.setFlatness(0.125);
    g.setStroke(new BasicStroke(3));
    g.translate(4, 8);
    g.scale(3, 2);
    g.setClip(2, 5, 19, 23);
    g.getTransform().setToIdentity();
    assertEquals(new AffineTransform(3, 0, 0, 2, 4, 8), g.getTransform());
    WMFGraphics2D child = (WMFGraphics2D) g.create();
    assertEquals(g.getClipBounds(), child.getClipBounds());
    assertEquals(g.getStroke(), child.getStroke());
    assertEquals(0.125, child.getFlatness());
    child.translate(3, 2);
    child.setPaint(Color.RED);
    child.setClip(null);
    child.setGDIFontDrawing(false);
    child.setGDIPenWidthDrawing(false);
    child.dispose();
    assertTrue(g.isGDIFontDrawing());
    assertTrue(g.isGDIPenWidthDrawing());
    assertEquals(Color.BLUE, g.getColor());
    assertNotNull(g.getClip());
    g.setClip(null);
    g.drawPolyline(new int[] {2, 4, 9}, new int[] {1, 5, 8}, 3);
    g.clearRect(1, 2, 8, 9);
    assertEquals(Color.BLUE, g.getPaint());
    g.dispose();
    List<Op> ops = records(file);
    one(ops, 0x325).expect(3, 10, 10, 16, 18, 31, 24);
    one(ops, 0x41f).expect(0, 255, 24, 31);
    assertTrue(
        all(ops, 0x2fc).stream()
            .anyMatch(o -> Arrays.equals(o.words(), new int[] {0, -256, 255, 0})));
  }

  @Test
  void signedVertices() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 250, 120, null, null);
    g.translate(-12, -17);
    g.drawLine(2, 3, 20, 26);
    g.fillPolygon(new int[] {1, 15, 12}, new int[] {6, 18, 20}, 3);
    g.dispose();
    List<Op> ops = records(w);
    one(ops, 0x325).expect(2, PIN ? -9 : -10, PIN ? -13 : -14, 8, 9);
    one(ops, 0x538).expect(1, 3, PIN ? -10 : -11, PIN ? -10 : -11, 3, 1, 0, 3);
  }

  @Test
  void closedPath() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 250, 120, null, null);
    g.translate(0.75, 0.625);
    g.drawPolygon(new int[] {1, 8, 16}, new int[] {5, 15, 3}, 3);
    g.dispose();
    one(records(w), 0x325).expect(4, 2, 6, 9, 16, 17, 4, PIN ? 1 : 2, PIN ? 5 : 6);
  }

  private static List<Polygon> contours(List<Op> ops) {
    List<Polygon> paths = new ArrayList<>();
    for (Op op : all(ops, 0x538)) {
      int[] a = op.words();
      int j = 1 + a[0];
      for (int i = 1; i <= a[0]; i++) {
        Polygon p = new Polygon();
        for (int k = 0; k < a[i]; k++) p.addPoint(a[j++], a[j++]);
        paths.add(p);
      }
      assertEquals(a.length, j);
    }
    return paths;
  }

  @Test
  void dashedStroke() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 120, 60, null, null);
    g.translate(10, 4);
    g.scale(2, 2);
    g.setStroke(
        new BasicStroke(
            4, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10, new float[] {6, 4}, 0));
    g.drawLine(1, 7, 31, 7);
    g.setStroke(new BasicStroke(1));
    g.drawLine(1, 23, 31, 23);
    g.dispose();
    List<Op> ops = records(w);
    one(ops, 0x325).expect(2, 12, 50, 72, 50);
    List<Polygon> paths = contours(ops);
    assertEquals(PIN ? 0 : 3, paths.size());
    for (int x = 10; x < 76; x++) {
      int column = x;
      boolean on = x >= 12 && x < 72 && (x - 12) % 20 < 12;
      assertEquals(!PIN && on, paths.stream().anyMatch(p -> p.contains(column + 0.5, 18.5)));
      assertFalse(paths.stream().anyMatch(p -> p.contains(column + 0.5, 23.5)));
    }
  }

  // Follow ClipboardHandler.writeMol2Metafile without opening a native clipboard.
  private static StereoMolecule depict(Graphics2D g, boolean bridge) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(10.0, 100.0);
    m.addAtom(210.0, 100.0);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    if (bridge) m.setBondQueryFeature(0, 1 << Molecule.cBondQFBridgeMinShift, true);
    Depictor2D d = new Depictor2D(m);
    d.updateCoords(g, new GenericRectangle(0, 0, 300, 200), AbstractDepictor.cModeInflateToMaxAVBL);
    d.paint(g);
    g.dispose();
    return m;
  }

  @Test
  void solidBond() throws IOException {
    WMF w = new WMF();
    StereoMolecule m = depict(new WMFGraphics2D(w, 300, 200, Color.BLACK, Color.WHITE), false);
    int[] xy = one(records(w), 0x325).words();
    assertEquals(2, xy[0]);
    assertEquals(Math.abs(m.getAtomX(0) - m.getAtomX(1)), Math.abs(xy[1] - xy[3]), 1);
    assertEquals(xy[2], xy[4]);
  }

  @Test
  void queryBridge() throws IOException {
    BufferedImage image = new BufferedImage(300, 200, BufferedImage.TYPE_INT_RGB);
    Graphics2D ref = image.createGraphics();
    ref.setColor(Color.WHITE);
    ref.fillRect(0, 0, 300, 200);
    ref.setColor(Color.BLACK);
    StereoMolecule m = depict(ref, true);
    assertTrue(m.isBondBridge(0));
    int x = (int) m.getAtomX(0), y = (int) m.getAtomY(0);
    assertEquals(Color.BLACK.getRGB(), image.getRGB(x + 2, y));
    assertEquals(Color.WHITE.getRGB(), image.getRGB(x + 6, y));
    WMF w = new WMF();
    depict(new WMFGraphics2D(w, 300, 200, Color.BLACK, Color.WHITE), true);
    List<Polygon> paths = contours(records(w));
    // Probe the first dash and gap away from the centered query label.
    assertFalse(paths.stream().anyMatch(p -> p.contains(x + 6.5, y + 0.25)));
    assertEquals(!PIN, paths.stream().anyMatch(p -> p.contains(x + 2.5, y + 0.25)));
  }

  private static BufferedImage image(int width, int height) {
    BufferedImage b = new BufferedImage(width, height, BufferedImage.TYPE_INT_RGB);
    for (int y = 0; y < height; y++)
      for (int x = 0; x < width; x++) b.setRGB(x, y, 1 + y * width + x);
    return b;
  }

  // Decode an opaque SRCCOPY into the unscaled source rectangle it displays.
  private static int[] pixels(Op op) {
    ByteBuffer data = ByteBuffer.wrap(op.data).order(ByteOrder.LITTLE_ENDIAN);
    assertEquals(0xcc0020, data.getInt());
    int h = data.getShort(), w = data.getShort(), sy = data.getShort(), sx = data.getShort();
    data.position(20);
    assertEquals(40, data.getInt());
    int width = data.getInt(), height = data.getInt();
    assertEquals(1, data.getShort());
    assertEquals(24, data.getShort());
    assertTrue(sx >= 0 && sy >= 0 && sx + w <= width && sy + h <= height);
    int stride = 4 * ((3 * width + 3) / 4);
    assertEquals(60 + height * stride, op.data.length);
    int[] rgb = new int[w * h];
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) {
        int offset = 60 + (height - 1 - sy - y) * stride + 3 * (sx + x);
        rgb[y * w + x] =
            (op.data[offset] & 255)
                | ((op.data[offset + 1] & 255) << 8)
                | ((op.data[offset + 2] & 255) << 16);
      }
    return rgb;
  }

  private static int[] draw(
      BufferedImage b, boolean background, boolean reverseSource, boolean reverseTarget)
      throws IOException {
    WMF file = new WMF();
    WMFGraphics g = new WMFGraphics(file, 100, 100, Color.BLACK, Color.WHITE);
    int w = b.getWidth(), h = b.getHeight();
    int x1 = reverseTarget ? w : 0, x2 = w - x1;
    int sx = reverseSource ? w : 0;
    try {
      if (background) assertTrue(g.drawImage(b, x1, 0, x2, h, sx, 0, w - sx, h, Color.WHITE, null));
      else assertTrue(g.drawImage(b, x1, 0, x2, h, sx, 0, w - sx, h, null));
    } finally {
      g.dispose();
    }
    return pixels(one(records(file), 0xb41));
  }

  @Test
  void ordinaryBitmaps() throws IOException {
    for (boolean background : new boolean[] {false, true}) {
      assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, draw(image(2, 3), background, false, false));
      assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, draw(image(3, 2), background, true, true));
      assertArrayEquals(new int[] {2, 1, 4, 3}, draw(image(2, 2), background, false, true));
      assertArrayEquals(new int[] {1, 2, 3}, draw(image(1, 3), background, true, false));
    }
  }

  @Test
  void horizontalMirror() throws IOException {
    for (boolean background : new boolean[] {false, true})
      for (boolean source : new boolean[] {false, true}) {
        assertArrayEquals(
            PIN ? new int[] {3, 2, 5, 4, 1, 6} : new int[] {3, 2, 1, 6, 5, 4},
            draw(image(3, 2), background, source, !source));
      }
  }

  @Test
  void portraitMirror() throws IOException {
    for (boolean background : new boolean[] {false, true})
      for (boolean source : new boolean[] {false, true}) {
        if (PIN)
          assertThrows(
              ArrayIndexOutOfBoundsException.class,
              () -> draw(image(2, 3), background, source, !source));
        else
          assertArrayEquals(
              new int[] {2, 1, 4, 3, 6, 5}, draw(image(2, 3), background, source, !source));
      }
  }

  @Test
  void imageOverloads() throws IOException {
    BufferedImage b = image(2, 3);
    WMF file = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(file, 100, 100, null, null);
    assertTrue(g.drawImage(b, 1, 2, null));
    assertTrue(g.drawImage(b, 1, 2, Color.WHITE, null));
    assertTrue(g.drawImage(b, 1, 2, 2, 3, null));
    assertTrue(g.drawImage(b, 1, 2, 2, 3, Color.WHITE, null));
    assertTrue(g.drawImage(b, 1, 2, 3, 5, 0, 0, 2, 3, null));
    assertTrue(g.drawImage(b, 1, 2, 3, 5, 0, 0, 2, 3, Color.WHITE, null));
    assertTrue(g.drawImage(b, java.awt.geom.AffineTransform.getTranslateInstance(1, 2), null));
    assertTrue(g.getTransform().isIdentity());
    g.dispose();
    List<Op> images = all(records(file), 0xb41);
    assertEquals(7, images.size());
    for (Op op : images) {
      assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, pixels(op));
      assertArrayEquals(new int[] {3, 2, 2, 1}, Arrays.copyOfRange(op.words(), 6, 10));
    }
  }

  @Test
  void dashGapsAndDisabledPen() throws IOException {
    WMF file = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(file, 100, 100, null, null);
    g.setStroke(
        new BasicStroke(
            2, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10, new float[] {6, 4}, 6));
    // This short path lies entirely inside the first gap.
    g.drawLine(0, 10, 3, 10);
    g.setGDIPenDrawing(false);
    g.drawLine(0, 20, 30, 20);
    g.setGDIPenDrawing(true);
    g.setStroke(new BasicStroke(1));
    g.drawLine(1, 30, 31, 30);
    g.dispose();
    List<Op> ops = records(file);
    assertTrue(all(ops, 0x538).isEmpty());
    one(ops, 0x325).expect(2, 1, 30, 31, 30);
  }

  @Test
  void arcAndFillStyleControls() throws IOException {
    WMF file = new WMF();
    WMFGraphics g = new WMFGraphics(file, 100, 100, Color.BLACK, Color.WHITE);
    g.setBrushFillStyle(2);
    g.setBrushHatch(3);
    assertEquals(2, g.getBrushFillStyle());
    g.setPenWidth(2);
    g.setPenStyle(0);
    g.drawArc(1, 2, 20, 10, 0, 90);
    g.fillArc(1, 2, 20, 10, 0, 90);
    g.fillOval(1, 2, 20, 10);
    g.fillRect(1, 2, 20, 10);
    g.fillRoundRect(1, 2, 20, 10, 3, 4);
    g.fillPolygon(new int[] {1, 5, 8}, new int[] {8, 9, 2}, 3);
    g.clearRect(1, 2, 20, 10);
    assertEquals(Color.BLACK, g.getColor());
    g.dispose();
    List<Op> ops = records(file);
    for (int code : new int[] {0x817, 0x81a}) one(ops, code).expect(-3, 11, 7, 31, 13, 22, 2, 1);
    one(ops, 0x418).expect(12, 21, 2, 1);
    one(ops, 0x61c).expect(4, 3, 12, 21, 2, 1);
    assertEquals(2, all(ops, 0x41b).size());
    for (Op op : all(ops, 0x41b)) op.expect(12, 21, 2, 1);
    one(ops, 0x324).expect(3, 1, 8, 5, 9, 8, 2);
    assertTrue(
        all(ops, 0x2fc).stream().anyMatch(op -> Arrays.equals(op.words(), new int[] {2, 0, 0, 3})));
  }

  private static int[] crop(
      boolean background, boolean srcReversed, boolean destReversed, int height)
      throws IOException {
    WMF w = new WMF();
    Graphics g = new WMFGraphics(w, 80, 60, Color.BLACK, Color.WHITE);
    BufferedImage input = image(1, 4);
    int sy = srcReversed ? height : 0;
    int dy = destReversed ? height : 0;
    if (background)
      assertTrue(
          g.drawImage(input, 0, dy, 1, height - dy, 0, sy, 1, height - sy, Color.WHITE, null));
    else assertTrue(g.drawImage(input, 0, dy, 1, height - dy, 0, sy, 1, height - sy, null));
    g.dispose();
    return pixels(one(records(w), 0xb41));
  }

  @Test
  void verticalCrops() throws IOException {
    assertArrayEquals(new int[] {1, 2}, crop(false, false, false, 2));
    assertArrayEquals(PIN ? new int[] {3, 4} : new int[] {1, 2}, crop(true, false, false, 2));
    for (boolean background : new boolean[] {false, true}) {
      assertArrayEquals(
          PIN ? new int[] {4, 3} : new int[] {2, 1}, crop(background, false, true, 2));
      assertArrayEquals(PIN ? new int[] {3, 4} : new int[] {1, 2}, crop(background, true, true, 2));
    }
    assertArrayEquals(new int[] {2, 1}, crop(false, true, false, 2));
    assertArrayEquals(PIN ? new int[] {4, 3} : new int[] {2, 1}, crop(true, true, false, 2));
  }

  @Test
  void wholeColumn() throws IOException {
    for (boolean background : new boolean[] {false, true})
      for (boolean reversed : new boolean[] {false, true}) {
        assertArrayEquals(new int[] {1, 2, 3, 4}, crop(background, reversed, reversed, 4));
        assertArrayEquals(new int[] {4, 3, 2, 1}, crop(background, reversed, !reversed, 4));
      }
  }

  private static AttributedCharacterIterator text() {
    AttributedString str = new AttributedString("O");
    str.addAttribute(java.awt.font.TextAttribute.FONT, new Font("Dialog", Font.PLAIN, 18));
    return str.getIterator();
  }

  @Test
  void attributedFloat() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 100, 100, null, null);
    g.drawString(text(), 12f, 32f);
    g.dispose();
    assertTrue(contours(records(w)).stream().anyMatch(p -> !p.getBounds().isEmpty()));
  }

  @Test
  void attributedInteger() throws IOException {
    // Stop after one nested call. The plain upstream call would overflow the stack.
    class Guard extends WMFGraphics2D {
      int calls;

      Guard(WMF w) {
        super(w, 100, 100, null, null);
      }

      @Override
      public void drawString(AttributedCharacterIterator it, int x, int y) {
        if (++calls == 1) super.drawString(it, x, y);
      }
    }
    WMF w = new WMF();
    Guard g = new Guard(w);
    g.drawString(text(), 12, 32);
    g.dispose();
    assertEquals(PIN ? 2 : 1, g.calls);
    List<Op> ops = records(w);
    if (PIN) assertTrue(contours(ops).isEmpty());
    else {
      WMF other = new WMF();
      Graphics2D ref = new WMFGraphics2D(other, 100, 100, null, null);
      ref.drawString(text(), 12f, 32f);
      ref.dispose();
      assertArrayEquals(one(records(other), 0x538).words(), one(ops, 0x538).words());
    }
  }

  @Test
  void curvesAndContours() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 120, 80, null, null);
    g.drawRect(5, 7, 40, 20);
    g.drawOval(5, 7, 40, 20);
    g.drawRoundRect(5, 7, 40, 20, 7, 5);
    g.drawArc(5, 7, 40, 20, 0, 90);
    g.fillRect(5, 7, 40, 20);
    g.fillOval(5, 7, 40, 20);
    g.fillRoundRect(5, 7, 40, 20, 7, 5);
    g.fillArc(5, 7, 40, 20, 0, 90);
    g.dispose();
    List<Op> ops = records(w);
    List<Op> edges = all(ops, 0x325);
    assertEquals(4, edges.size());
    for (int i = 0; i < edges.size(); i++) {
      int[] xy = edges.get(i).words();
      assertEquals(2 * xy[0] + 1, xy.length);
      for (int j = 1; j < xy.length; j += 2) {
        assertTrue(xy[j] >= 5 && xy[j] <= 45);
        assertTrue(xy[j + 1] >= 7 && xy[j + 1] <= 27);
      }
      if (i < 3) {
        assertEquals(xy[1], xy[xy.length - 2]);
        // The rounded rectangle starts at y = 7 + 5/2. Only its closing y is truncated.
        if (i == 2) assertEquals(10, xy[2]);
        assertEquals(i == 2 && PIN ? 9 : xy[2], xy[xy.length - 1]);
      } else {
        assertEquals(45, xy[1]);
        assertEquals(17, xy[2]);
        assertEquals(25, xy[xy.length - 2]);
        assertEquals(7, xy[xy.length - 1]);
      }
    }
    assertEquals(3, contours(ops).size());
    for (Polygon p : contours(ops)) assertEquals(new Rectangle(5, 7, 40, 20), p.getBounds());
    int[] arc = one(ops, 0x324).words();
    assertEquals(25, arc[arc.length - 2]);
    assertEquals(17, arc[arc.length - 1]);
  }

  @Test
  void transformsAndHints() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 120, 80, null, null);
    assertNotNull(g.getDeviceConfiguration());
    g.setComposite(AlphaComposite.Src);
    assertEquals(AlphaComposite.Src, g.getComposite());
    g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_OFF);
    assertEquals(
        RenderingHints.VALUE_ANTIALIAS_OFF, g.getRenderingHint(RenderingHints.KEY_ANTIALIASING));
    RenderingHints hints = g.getRenderingHints();
    g.addRenderingHints(
        new RenderingHints(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON));
    assertEquals(
        RenderingHints.VALUE_ANTIALIAS_ON, g.getRenderingHint(RenderingHints.KEY_ANTIALIASING));
    g.setRenderingHints(hints);
    assertEquals(
        RenderingHints.VALUE_ANTIALIAS_OFF, g.getRenderingHint(RenderingHints.KEY_ANTIALIASING));
    g.rotate(Math.PI / 2);
    g.rotate(-Math.PI / 2, 0, 0);
    g.transform(AffineTransform.getTranslateInstance(9, 2));
    g.shear(1, 0);
    g.drawLine(2, 4, 6, 8);
    g.setTransform(new AffineTransform());
    g.clip(new Rectangle(1, 3, 10, 20));
    g.clipRect(2, 2, 30, 12);
    assertEquals(new Rectangle(2, 3, 9, 11), g.getClipBounds());
    g.setClip(null);
    assertTrue(g.hit(new Rectangle(1, 1, 5, 5), new Rectangle(2, 2, 8, 8), false));
    assertFalse(g.hit(new Rectangle(15, 15, 5, 5), new Rectangle(2, 2, 8, 8), false));
    g.dispose();
    one(records(w), 0x325).expect(2, 15, 6, 23, 10);
  }

  @Test
  void imageFiltersAndOffsets() throws IOException {
    WMF w = new WMF();
    WMFGraphics2D g = new WMFGraphics2D(w, 120, 80, null, null);
    BufferedImage b = image(3, 2);
    g.drawRenderedImage(b, AffineTransform.getTranslateInstance(7, 8));
    g.drawImage(b, new java.awt.image.RescaleOp(2f, 0f, null), 7, 8);
    g.dispose();
    List<Op> drawn = all(records(w), 0xb41);
    assertEquals(2, drawn.size());
    for (Op op : drawn)
      assertArrayEquals(new int[] {2, 3, 8, 7}, Arrays.copyOfRange(op.words(), 6, 10));
    assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, pixels(drawn.getFirst()));
    assertArrayEquals(new int[] {2, 4, 6, 8, 10, 12}, pixels(drawn.getLast()));
  }

  @Test
  void transparentMask() throws IOException {
    WMF w = new WMF();
    WMFGraphics g = new WMFGraphics(w, 80, 60, Color.BLACK, Color.WHITE);
    BufferedImage b = new BufferedImage(2, 1, BufferedImage.TYPE_INT_ARGB);
    b.setRGB(0, 0, 0x00aabbcc);
    b.setRGB(1, 0, 0xff345678);
    assertTrue(g.drawImage(b, 10, 20, null));
    assertTrue(g.drawImage(b, 10, 20, Color.RED, null));
    g.dispose();
    List<Op> dibs = all(records(w), 0xb41);
    assertEquals(3, dibs.size());
    assertEquals(
        0x8800c6, ByteBuffer.wrap(dibs.getFirst().data).order(ByteOrder.LITTLE_ENDIAN).getInt());
    assertEquals(
        0xee0086, ByteBuffer.wrap(dibs.get(1).data).order(ByteOrder.LITTLE_ENDIAN).getInt());
    assertArrayEquals(
        java.util.HexFormat.of().parseHex("ffffff0000000000"),
        Arrays.copyOfRange(dibs.getFirst().data, 60, 68));
    assertArrayEquals(
        java.util.HexFormat.of().parseHex("0000007856340000"),
        Arrays.copyOfRange(dibs.get(1).data, 60, 68));
    assertArrayEquals(new int[] {0xff0000, 0x345678}, pixels(dibs.getLast()));
  }

  @Test
  void mirroredCropCancellation() throws IOException {
    // The pin selects the wrong row after also swapping pixels across rows.
    // Fixing either mistake alone makes this previously correct crop fail.
    for (boolean source : new boolean[] {false, true}) {
      WMF w = new WMF();
      Graphics g = new WMFGraphics(w, 80, 60, Color.BLACK, Color.WHITE);
      int dx = source ? 0 : 2, sx = 2 - dx;
      assertTrue(g.drawImage(image(4, 2), dx, 0, 2 - dx, 1, sx, 1, 2 - sx, 2, Color.WHITE, null));
      g.dispose();
      assertArrayEquals(new int[] {6, 5}, pixels(one(records(w), 0xb41)));
    }
  }
}
