import static com.actelion.research.chem.AbstractDepictor.cDModeNoTabus;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.ReactionArrow;
import com.actelion.research.gui.LookAndFeelHelper;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.SwingDrawContext;
import com.actelion.research.gui.swing.SwingImage;
import com.actelion.research.gui.wmf.*;
import java.awt.*;
import java.awt.font.GlyphVector;
import java.awt.geom.*;
import java.awt.image.*;
import java.util.ArrayList;
import java.util.List;
import javax.swing.UIManager;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class SwingDrawingTest {
  // Record the Java2D input, before integer WMF conversion or rasterization.
  private record Mark(Shape shape, BasicStroke stroke, boolean filled) {}

  private static final class Trace extends WMFGraphics2D implements AutoCloseable {
    final List<Mark> marks = new ArrayList<>();
    final List<int[]> boxes = new ArrayList<>();
    Image image;
    String text;
    GlyphVector glyphs;
    float x, y;

    Trace() {
      super(new WMF(), 400, 200, Color.BLACK, Color.WHITE);
      setFont(new Font(Font.DIALOG, Font.PLAIN, 12));
    }

    @Override
    public void draw(Shape shape) {
      marks.add(new Mark(shape, (BasicStroke) getStroke(), false));
    }

    @Override
    public void fill(Shape shape) {
      marks.add(new Mark(shape, (BasicStroke) getStroke(), true));
    }

    @Override
    public void drawString(String s, float x, float y) {
      text = s;
      this.x = x;
      this.y = y;
    }

    @Override
    public void drawGlyphVector(GlyphVector v, float x, float y) {
      glyphs = v;
      this.x = x;
      this.y = y;
    }

    @Override
    public boolean drawImage(Image img, int x, int y, ImageObserver observer) {
      image = img;
      boxes.add(new int[] {x, y});
      return true;
    }

    @Override
    public boolean drawImage(
        Image img,
        int x1,
        int y1,
        int x2,
        int y2,
        int u1,
        int v1,
        int u2,
        int v2,
        ImageObserver observer) {
      image = img;
      boxes.add(new int[] {x1, y1, x2, y2, u1, v1, u2, v2});
      return true;
    }

    @Override
    public void close() {
      dispose();
    }
  }

  // Swing applies a half-unit translation to some stroked shapes on macOS.
  private static double shift() {
    return System.getProperty("os.name").toLowerCase(java.util.Locale.ROOT).contains("mac")
        ? -0.5
        : 0;
  }

  private static void line(Mark m, double x1, double y1, double x2, double y2) {
    assertFalse(m.filled);
    var l = assertInstanceOf(Line2D.class, m.shape);
    assertArrayEquals(
        new double[] {x1 + shift(), y1 + shift(), x2 + shift(), y2 + shift()},
        new double[] {l.getX1(), l.getY1(), l.getX2(), l.getY2()},
        1e-10);
  }

  @Test
  void strokes() {
    try (var g = new Trace()) {
      var c = new SwingDrawContext(g);
      GenericDrawContext api = c;
      var original =
          new BasicStroke(
              2.25f, BasicStroke.CAP_SQUARE, BasicStroke.JOIN_BEVEL, 10, new float[] {1, 4}, 0.5f);
      g.setStroke(original);
      assertEquals(2.25f, api.getLineWidth());
      api.drawDottedLine(-2.75, 6.5, 8, 2.25);
      assertSame(original, g.getStroke());
      line(g.marks.get(0), -2.75, 6.5, 8, 2.25);
      var dash = g.marks.get(0).stroke;
      assertArrayEquals(new float[] {6.75f}, dash.getDashArray());
      assertEquals(0, dash.getDashPhase());
      c.setLineWidth(0.375f);
      var thin = (BasicStroke) g.getStroke();
      assertEquals(0.375f, c.getLineWidth());
      assertEquals(BasicStroke.CAP_ROUND, thin.getEndCap());
      assertEquals(BasicStroke.JOIN_ROUND, thin.getLineJoin());
      c.drawDottedLine(1, 2, 3, 4);
      assertSame(thin, g.getStroke());
      assertArrayEquals(new float[] {1.125f}, g.marks.get(1).stroke.getDashArray());
      api.drawLine(2, 3, 4, 5);
      line(g.marks.get(2), 2, 3, 4, 5);
      assertNull(g.marks.get(2).stroke.getDashArray());
      assertThrows(IllegalArgumentException.class, () -> api.setLineWidth(-1));
      assertSame(thin, g.getStroke());
      api.setLineWidth(0);
      c.drawLine(5, 6, 7, 8);
      assertEquals(0, g.marks.get(3).stroke.getLineWidth());
      var zero = g.getStroke();
      assertThrows(IllegalArgumentException.class, () -> c.drawDottedLine(5, 6, 7, 8));
      assertSame(zero, g.getStroke());
      assertEquals(4, g.marks.size());
    }
  }

  @Test
  void boxesAndCircles() {
    try (var g = new Trace()) {
      var c = new SwingDrawContext(g);
      GenericDrawContext api = c;
      c.drawRectangle(1.25, -2, 4.5, 7);
      api.fillRectangle(1.25, -2, 4.5, 7);
      api.drawRectangle(3, 4, 5, 6);
      c.fillRectangle(3, 4, 5, 6);
      c.drawCircle(-2, 3.5, 8.5);
      api.fillCircle(-2, 3.5, 8.5);
      api.drawCircle(1, 2, 3);
      c.fillCircle(1, 2, 3);
      double d = shift();
      double[][] dims = {
        {1.25, -2, 4.5, 7}, {3, 4, 5, 6}, {-2 + d, 3.5 + d, 8.5, 8.5}, {1 + d, 2 + d, 3, 3}
      };
      assertEquals(8, g.marks.size());
      for (int i = 0; i < 8; i++) {
        var m = g.marks.get(i);
        assertEquals(i % 2 == 1, m.filled);
        if (i < 4) assertInstanceOf(Rectangle2D.class, m.shape);
        else assertInstanceOf(Ellipse2D.class, m.shape);
        var b = m.shape.getBounds2D();
        assertArrayEquals(
            dims[i / 2], new double[] {b.getX(), b.getY(), b.getWidth(), b.getHeight()});
      }
    }
  }

  private static void path(Mark mark, boolean filled, double... xy) {
    assertEquals(filled, mark.filled);
    PathIterator it = mark.shape.getPathIterator(null);
    assertEquals(PathIterator.WIND_NON_ZERO, it.getWindingRule());
    double[] coords = new double[6];
    double d = filled ? 0 : shift();
    for (int i = 0; i < xy.length; i += 2) {
      assertEquals(
          i == 0 ? PathIterator.SEG_MOVETO : PathIterator.SEG_LINETO, it.currentSegment(coords));
      assertEquals(xy[i] + d, coords[0]);
      assertEquals(xy[i + 1] + d, coords[1]);
      it.next();
    }
    assertFalse(it.isDone(), "polygon is missing the closing segment");
    assertEquals(PathIterator.SEG_CLOSE, it.currentSegment(coords));
    it.next();
    assertTrue(it.isDone());
  }

  @Test
  void polygons() {
    try (var g = new Trace()) {
      var c = new SwingDrawContext(g);
      GenericDrawContext api = c;
      var p = new GenericPolygon(1);
      p.addPoint(-3, 0.5);
      p.addPoint(5, 6.75);
      p.addPoint(8, 1.5);
      api.drawPolygon(p);
      c.fillPolygon(p);
      p.clear();
      p.addPoint(5, 6);
      p.addPoint(12, 6);
      p.addPoint(8, 1);
      c.drawPolygon(p);
      api.fillPolygon(p);
      assertEquals(6, g.marks.size());
      for (int i = 0; i < 3; i++) {
        path(g.marks.get(i), i == 1, -3, 0.5, 5, 6.75, 8, 1.5);
        path(g.marks.get(i + 3), i == 1, 5, 6, 12, 6, 8, 1);
      }
    }
  }

  @Test
  void coordinatesAndCrop() {
    try (var g = new Trace()) {
      var c = new SwingDrawContext(g);
      GenericDrawContext api = c;
      GenericImage img = api.createARGBImage(21, 12);
      assertEquals(21, img.getWidth());
      assertEquals(12, img.getHeight());
      var data = assertInstanceOf(BufferedImage.class, img.get());
      assertEquals(BufferedImage.TYPE_INT_ARGB, data.getType());
      var alias = new SwingImage(data);
      assertSame(data, alias.get());
      assertEquals(21, alias.getWidth());
      assertEquals(12, alias.getHeight());
      c.drawImage(img, -2.75, 3.5);
      assertSame(data, g.image);
      api.drawImage(img, 1, 2, 3.25, 5.75, 6.5, 4);
      c.drawImage(img, 2, 3, 5, 6, 7, 8, 10, 12);
      var small = c.createARGBImage(9, 8);
      api.drawImage(small, 2.75, -1.5);
      c.drawImage(small, 0, 1, 8, 6, 6, 3);
      api.drawImage(small, 0, 1, 5, 3, 7, 2, 10, 6);
      assertSame(small.get(), g.image);
      int[][] expected = {
        {-3, 4},
        {3, 6, 10, 10, 1, 2, 8, 6},
        {7, 8, 17, 20, 2, 3, 7, 9},
        {3, -1},
        {8, 6, 14, 9, 0, 1, 6, 4},
        {7, 2, 17, 8, 0, 1, 5, 4}
      };
      assertEquals(expected.length, g.boxes.size());
      for (int i = 0; i < expected.length; i++) assertArrayEquals(expected[i], g.boxes.get(i));
    }
  }

  private static int palette(String key) {
    var color = UIManager.getColor("TextArea." + key);
    return color == null ? 0 : color.getRGB();
  }

  @Test
  void stylesAndText() {
    try (var g = new Trace()) {
      var c = new SwingDrawContext(g);
      GenericDrawContext api = c;
      g.setColor(new Color(0x12345678, true));
      assertEquals(0x12345678, c.getRGB());
      api.setRGB(0x12345678);
      assertEquals(0xff345678, c.getRGB());
      assertEquals(g.getColor(), g.getPaint());
      c.setRGB(0x009abcde);
      assertEquals(0xff9abcde, api.getRGB());
      assertEquals(palette("foreground"), api.getForegroundRGB());
      assertEquals(api.getForegroundRGB(), c.getForegroundRGB());
      assertEquals(palette("background"), c.getBackgroundRGB());
      assertEquals(api.getBackgroundRGB(), c.getBackgroundRGB());
      assertEquals(palette("selectionBackground"), c.getSelectionBackgroundRGB());
      assertEquals(api.getSelectionBackgroundRGB(), c.getSelectionBackgroundRGB());
      assertEquals(LookAndFeelHelper.isDarkLookAndFeel(), api.isDarkBackground());
      assertEquals(api.isDarkBackground(), c.isDarkBackground());
      for (int style = 0; style < 4; style++) {
        api.setFont(18, (style & 1) != 0, (style & 2) != 0);
        assertEquals(style, g.getFont().getStyle());
        assertEquals(18, c.getFontSize());
      }
      c.setFont(15, false, false);
      assertEquals(15, api.getFontSize());
      assertEquals(Font.PLAIN, g.getFont().getStyle());
      assertEquals(0, c.getBounds("").getWidth());
      assertTrue(api.getBounds("Cl").getWidth() > 0);
      c.drawString(8.75, -1.5, "Cl");
      assertEquals("Cl", g.text);
      assertEquals(9, g.x);
      assertEquals(-1, g.y);
      api.drawString(-1.75, 3.25, "N");
      assertEquals("N", g.text);
      assertEquals(-2, g.x);
      assertEquals(3, g.y);
      c.drawCenteredString(50, 20, "Br");
      assertEquals(50, g.x + g.glyphs.getLogicalBounds().getWidth() / 2, Math.ulp(g.x));
      assertEquals(25, g.y);
      api.drawCenteredString(75, 30, "O");
      assertEquals(75, g.x + g.glyphs.getLogicalBounds().getWidth() / 2, Math.ulp(g.x));
      assertEquals(35, g.y);
    }
  }

  @Test
  void arrow() {
    try (var g = new Trace()) {
      var arrow = new ReactionArrow();
      arrow.setCoordinates(10, 20, 40, 60);
      arrow.draw(new SwingDrawContext(g), new DepictorTransformation(2, 5, -3));
      assertEquals(3, g.marks.size());
      line(g.marks.get(0), 25, 37, 85, 117);
      assertEquals(2, g.marks.get(0).stroke.getLineWidth());
      // Axial coordinates 1.025, 0.8, 0.95, 0.8 with transverse offsets 0, -0.1, 0, +0.1.
      for (int i = 1; i <= 2; i++)
        path(g.marks.get(i), i == 1, 86.5, 119, 81, 95, 82, 113, 65, 107);
      assertTrue(arrow.contains(25, 40));
    }
  }

  private static StereoMolecule pair(int type, double length) {
    var m = new StereoMolecule();
    m.addAtom(20., 30.);
    m.addAtom(20. + length, 30.);
    m.addBond(0, 1, type);
    return m;
  }

  private static void render(StereoMolecule m, Trace g, boolean generic) {
    if (generic) new GenericDepictor(m, cDModeNoTabus).paint(new SwingDrawContext(g));
    else new Depictor2D(m, cDModeNoTabus).paint(g);
  }

  @Test
  void bonds() {
    for (boolean generic : new boolean[] {true, false})
      for (int order = 1; order <= 3; order++) {
        try (var g = new Trace()) {
          var m = pair(new int[] {0, cBondTypeSingle, cBondTypeDouble, cBondTypeTriple}[order], 60);
          render(m, g, generic);
          assertEquals(order, g.marks.size());
          for (int i = 0; i < order; i++) {
            double y = new double[] {30, 39, 21}[i];
            var mark = g.marks.get(i);
            line(mark, 20, y, 80, y);
            assertNull(mark.stroke.getDashArray());
            assertEquals(3.6f, mark.stroke.getLineWidth());
          }
          assertEquals(order, m.getBondOrder(0));
          assertEquals(20, m.getAtomX(0));
          assertEquals(80, m.getAtomX(1));
        }
      }
  }

  @Test
  void queryBridge() {
    for (boolean generic : new boolean[] {true, false})
      try (var g = new Trace()) {
        var m = pair(cBondTypeSingle, 60);
        m.setFragment(true);
        m.setBondQueryFeature(0, 1 << cBondQFBridgeMinShift, true);
        render(m, g, generic);
        var lines = g.marks.stream().filter(x -> x.shape instanceof Line2D).toList();
        assertEquals(1, lines.size());
        line(lines.get(0), 20, 30, 80, 30);
        var stroke = lines.get(0).stroke;
        assertEquals(2.16f, stroke.getLineWidth());
        assertArrayEquals(new float[] {3 * 2.16f}, stroke.getDashArray());
        assertNull(((BasicStroke) g.getStroke()).getDashArray());
        assertEquals(1, m.getBondBridgeMinSize(0));
      }
  }

  @Test
  void solidWedge() {
    for (boolean generic : new boolean[] {true, false})
      try (var g = new Trace()) {
        var m = pair(cBondTypeUp, 72);
        render(m, g, generic);
        var fills = g.marks.stream().filter(Mark::filled).toList();
        assertEquals(2, fills.size());
        path(fills.get(0), true, 20, 30, 56, 34, 56, 26);
        path(fills.get(1), true, 56, 26, 56, 34, 92, 38, 92, 22);
        assertEquals(cBondTypeUp, m.getBondType(0));
      }
  }
}
