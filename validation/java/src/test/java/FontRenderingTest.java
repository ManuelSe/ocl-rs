import static com.actelion.research.chem.AbstractDepictor.*;
import static java.awt.RenderingHints.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.generic.GenericRectangle;
import com.actelion.research.gui.wmf.WMF;
import com.actelion.research.gui.wmf.WMFGraphics2D;
import java.awt.Color;
import java.awt.Font;
import java.awt.font.FontRenderContext;
import java.awt.font.GlyphVector;
import java.awt.geom.AffineTransform;
import java.awt.image.BufferedImage;
import java.io.ByteArrayInputStream;
import java.io.StringReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.Map;
import java.util.TreeMap;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;
import org.w3c.dom.Element;
import org.xml.sax.InputSource;

@Isolated // SVG identifiers and global drawing options
@SuppressWarnings("deprecation") // Include legacy AWT Depictor on Graphics2D surfaces.
class FontRenderingTest {
  private static final boolean PIN = true;
  private static final String LABEL = "ClWWW";
  private static final GenericRectangle FRAME = new GenericRectangle(0, 0, 330, 240);
  private static final int MODE = cModeInflateToMaxAVBL | 40;

  private static StereoMolecule pair(String display) {
    var m = new StereoMolecule();
    m.addAtom(0., 0.);
    m.addAtom(1., 0.);
    m.addBond(0, 1);
    m.setAtomCustomLabel(1, display);
    return m;
  }

  private static Font face() throws Exception {
    String specified = System.getProperty("ocl.test.font");
    if (specified == null) return new Font(Font.SANS_SERIF, Font.PLAIN, 12);
    byte[] data = Files.readAllBytes(Path.of(specified));
    assertEquals(
        "ae7b7855e115a5966d8b1b3f80f254ccc117ec86f9965e202ee2940453837280",
        HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data)));
    return Font.createFont(Font.TRUETYPE_FONT, new ByteArrayInputStream(data)).deriveFont(12f);
  }

  // Inspect actual vector input before WMF path conversion and integer rounding.
  private static final class Surface extends WMFGraphics2D implements AutoCloseable {
    GlyphVector vector;
    float left, baseline;
    int draws;

    Surface(Font font) {
      super(new WMF(), 640, 480, Color.BLACK, Color.WHITE);
      setFont(font);
      setRenderingHint(KEY_FRACTIONALMETRICS, VALUE_FRACTIONALMETRICS_OFF);
    }

    @Override
    public void drawGlyphVector(GlyphVector v, float x, float y) {
      draws++;
      vector = v;
      left = x;
      baseline = y;
      super.drawGlyphVector(v, x, y);
    }

    @Override
    public void close() {
      dispose();
    }

    void check(Font font, FontRenderContext metrics, int count, int center, int y) {
      assertEquals(count, draws);
      assertEquals(font, vector.getFont());
      assertEquals(metrics, vector.getFontRenderContext());
      var expected = font.createGlyphVector(metrics, LABEL);
      assertArrayEquals(
          expected.getGlyphCodes(0, LABEL.length(), null),
          vector.getGlyphCodes(0, LABEL.length(), null));
      double width = expected.getLogicalBounds().getWidth();
      assertEquals(width, vector.getLogicalBounds().getWidth());
      // The vector origin is passed through a float API.
      assertEquals((double) center, left + width / 2, Math.ulp(left));
      assertEquals(y + 8f, baseline);
    }
  }

  @Test
  void vectorLabels() throws Exception {
    for (Font f :
        new Font[] {
          face(),
          new Font(Font.MONOSPACED, Font.PLAIN, 11),
          new Font(Font.SERIF, Font.BOLD, 15),
          face().deriveFont(AffineTransform.getScaleInstance(1.2, 1))
        }) {
      try (var g = new Surface(f)) {
        g.scale(1.25, 1.25);
        g.setRenderingHint(KEY_FRACTIONALMETRICS, VALUE_FRACTIONALMETRICS_ON);
        var d = new Depictor2D(pair(LABEL));
        d.validateView(g, FRAME, MODE);
        assertEquals(0, g.draws);
        var font = f.deriveFont(Font.PLAIN, 24f);
        for (int repeat = 1; repeat <= 2; repeat++) {
          d.paint(g);
          g.check(font, g.getFontRenderContext(), repeat, 185, 120);
        }
        var b = d.getBoundingRect();
        var ink = g.vector.getVisualBounds();
        assertTrue(b.x <= g.left + ink.getMinX() && g.left + ink.getMaxX() <= b.x + b.width);
        assertTrue(
            b.y <= g.baseline + ink.getMinY() && g.baseline + ink.getMaxY() <= b.y + b.height);
        assertEquals(1., d.getMolecule().getAtomX(1));
        assertEquals(LABEL, d.getMolecule().getAtomCustomLabel(1));
      }
    }
  }

  @Test
  void fontFace() throws Exception {
    var first = face();
    var d = new Depictor2D(pair(LABEL));
    for (Font supplied :
        new Font[] {
          first,
          new Font(Font.MONOSPACED, Font.PLAIN, 12),
          new Font(Font.SERIF, Font.PLAIN, 12),
          first.deriveFont(AffineTransform.getScaleInstance(1.25, 1)),
          first
        }) {
      try (var g = new Surface(supplied)) {
        d.validateView(g, FRAME, MODE);
        d.paint(g);
        var expected = (PIN ? first : supplied).deriveFont(Font.PLAIN, 24f);
        g.check(expected, g.getFontRenderContext(), 1, 185, 120);
        assertEquals(
            185 + g.vector.getLogicalBounds().getWidth() / 2 + 3 + 4,
            d.getBoundingRect().x + d.getBoundingRect().width,
            1e-5);
      }
    }
    var fractional = first.deriveFont(24.25f);
    try (var g = new Surface(fractional)) {
      var fresh = new Depictor2D(pair(LABEL));
      fresh.setTransformation(new DepictorTransformation(40, 100, 100));
      fresh.paint(g);
      g.check(PIN ? fractional : first.deriveFont(24f), g.getFontRenderContext(), 1, 140, 100);
    }
  }

  @Test
  void renderContext() throws Exception {
    for (int step = 0; step < 3; step++) {
      var font = face().deriveFont(24f);
      try (var g = new Surface(font)) {
        var d = new Depictor2D(pair(LABEL));
        d.setTransformation(new DepictorTransformation(40, 100, 100));
        var original = g.getFontRenderContext();
        d.paint(g);
        g.check(font, original, 1, 140, 100);
        switch (step) {
          case 0 -> g.scale(1.25, 1.25);
          case 1 -> g.setRenderingHint(KEY_FRACTIONALMETRICS, VALUE_FRACTIONALMETRICS_ON);
          case 2 -> g.rotate(Math.PI / 12);
        }
        var changed = g.getFontRenderContext();
        assertNotEquals(original, changed);
        d.paint(g);
        g.check(font, PIN ? original : changed, 2, 140, 100);
        g.setTransform(new AffineTransform());
        g.setRenderingHint(KEY_FRACTIONALMETRICS, VALUE_FRACTIONALMETRICS_OFF);
        assertEquals(original, g.getFontRenderContext());
        d.paint(g);
        g.check(font, original, 3, 140, 100);
      }
    }
  }

  @Test
  void rasterBounds() throws Exception {
    for (double scale : new double[] {1., 1.25, 2.}) {
      var canvas = new BufferedImage(660, 480, BufferedImage.TYPE_INT_ARGB);
      var g = canvas.createGraphics();
      try {
        g.setFont(face());
        g.scale(scale, scale);
        var d = new Depictor2D(new SmilesParser().parseMolecule("[13CH3][15NH3+]"));
        d.validateView(g, FRAME, MODE);
        d.paint(g);
        var b = d.getBoundingRect();
        int count = 0;
        for (int y = 0; y < canvas.getHeight(); y++) {
          for (int x = 0; x < canvas.getWidth(); x++) {
            if (canvas.getRGB(x, y) >>> 24 == 0) continue;
            count++;
            assertTrue(x >= Math.floor(scale * b.x) && x < Math.ceil(scale * (b.x + b.width)));
            assertTrue(y >= Math.floor(scale * b.y) && y < Math.ceil(scale * (b.y + b.height)));
          }
        }
        assertTrue(count > 0);
      } finally {
        g.dispose();
      }
    }
  }

  private static final class Legacy extends Depictor {
    final Map<String, Integer> actual = new TreeMap<>(), requested = new TreeMap<>();

    Legacy(String smiles) throws Exception {
      super(new SmilesParser().parseMolecule(smiles));
    }

    @Override
    public void drawString(String text, double x, double y) {
      actual.put(text, mContext.getFont().getSize());
      requested.put(text, getTextSize());
      super.drawString(text, x, y);
    }
  }

  @Test
  void legacyLimit() throws Exception {
    try (var g = new Surface(face())) {
      var d = new Legacy("CCl");
      d.validateView(g, FRAME, MODE);
      d.paint(g);
      assertEquals(Map.of("Cl", 16), d.actual);
      d.setMaximumTextSize(12);
      d.paint(g);
      assertEquals(Map.of("Cl", 12), d.actual);
      d.setRGB(0x114477);
      assertEquals(new Color(0x114477), g.getColor());
    }
  }

  @Test
  void legacySizes() throws Exception {
    for (String smiles : new String[] {"[13CH3]O", "[NH3+]C", "C[18OH]", "[13CH3][15NH2]"}) {
      try (var g = new Surface(face())) {
        var d = new Legacy(smiles);
        d.validateView(g, FRAME, cModeInflateToMaxAVBL | 24);
        d.paint(g);
        assertTrue(d.requested.containsValue(9));
        assertTrue(d.requested.containsValue(14));
        assertEquals(d.requested.keySet(), d.actual.keySet());
        for (String label : d.requested.keySet()) {
          int size = label.matches("[A-Z]") ? 14 : 9;
          assertEquals(size, d.requested.get(label));
          assertEquals(PIN ? 14 : size, d.actual.get(label));
        }
      }
    }
    try (var g = new Surface(face())) {
      var d = new Legacy("CC");
      d.validateView(g, FRAME, MODE);
      for (int size : new int[] {16, 10, 16, 10}) d.setTextSize(size);
      assertEquals(10, d.getTextSize());
      assertEquals(PIN ? 16 : 10, g.getFont().getSize());
      d.setTextSize(13);
      var changed = new Font(Font.MONOSPACED, Font.PLAIN, 22);
      g.setFont(changed);
      d.setTextSize(13);
      assertEquals(PIN ? changed : changed.deriveFont(13f), g.getFont());
    }
  }

  private static void checkSvg(int length, int requested, int emitted) throws Exception {
    for (boolean legacy : new boolean[] {false, true}) {
      var m = pair(null);
      m.setAtomicNo(1, 17);
      var d = new SVGDepictor(m, "size");
      d.setLegacyMode(legacy);
      d.validateView(null, FRAME, cModeInflateToMaxAVBL | length);
      d.paint(null);
      var factory = DocumentBuilderFactory.newInstance();
      factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
      var doc = factory.newDocumentBuilder().parse(new InputSource(new StringReader(d.toString())));
      var texts = doc.getElementsByTagName("text");
      assertEquals(1, texts.getLength());
      var text = (Element) texts.item(0);
      assertEquals("Cl", text.getTextContent());
      assertEquals(Integer.toString(emitted), text.getAttribute("font-size"));
      assertEquals(120 + requested / 3, Integer.parseInt(text.getAttribute("y")));
      if (!legacy) {
        var group = (Element) doc.getElementsByTagName("g").item(0);
        assertTrue(group.getAttribute("style").contains("font-size:" + requested + "px;"));
      }
    }
  }

  @Test
  void svgNeighbours() throws Exception {
    checkSvg(15, 9, 9);
    checkSvg(18, 11, 11);
    checkSvg(20, 12, 12);
    checkSvg(40, 24, 24);
  }

  @Test
  void svgInitialSize() throws Exception {
    checkSvg(16, 10, PIN ? 12 : 10);
    checkSvg(17, 10, PIN ? 12 : 10);
  }
}
