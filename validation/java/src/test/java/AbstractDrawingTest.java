import static com.actelion.research.chem.AbstractDepictor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.ReactionArrow;
import com.actelion.research.gui.generic.GenericPolygon;
import com.actelion.research.gui.generic.GenericRectangle;
import com.actelion.research.gui.swing.SwingDrawContext;
import java.awt.Color;
import java.awt.image.BufferedImage;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

@SuppressWarnings("deprecation")
class AbstractDrawingTest {
  private static final double EPS = 1e-10;
  private static final int MODE = cModeInflateToMaxAVBL | 20;
  private static final GenericRectangle VIEW = new GenericRectangle(0, 0, 120, 80);

  // Two bonds of length five, with neither parallel to a coordinate axis.
  private static StereoMolecule ethanol() {
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) {
      m.addAtom(i == 2 ? 8 : 6);
      m.setAtomX(i, 3 * i - 2);
      m.setAtomY(i, i == 1 ? 3 : -1);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  private record Label(String text, int size, int color) {}

  private record Disk(double x, double y, double diameter, int color) {}

  private static class Recorder extends AbstractDepictor<Void> {
    final List<Label> labels = new ArrayList<>();
    final List<Disk> disks = new ArrayList<>();
    int rgb, size;
    double width;

    Recorder(StereoMolecule m) {
      super(m);
    }

    Recorder(StereoMolecule m, int mode) {
      super(m, mode);
    }

    protected void drawBlackLine(DepictorLine line) {}

    protected void drawDottedLine(DepictorLine line) {}

    protected void drawPolygon(GenericPolygon p) {}

    protected void drawString(String text, double x, double y) {
      labels.add(new Label(text, size, rgb));
    }

    protected void fillCircle(double x, double y, double d) {
      disks.add(new Disk(x + d / 2, y + d / 2, d, rgb & 0xffffff));
    }

    protected double getLineWidth() {
      return width;
    }

    protected double getStringWidth(String text) {
      return size * text.length() * 0.5;
    }

    protected int getTextSize() {
      return size;
    }

    protected void setTextSize(int value) {
      size = value;
    }

    protected void setLineWidth(double value) {
      width = value;
    }

    protected void setRGB(int value) {
      rgb = value;
    }

    List<String> symbols() {
      labels.clear();
      paint(null);
      return labels.stream().map(Label::text).sorted().toList();
    }
  }

  private static void bounds(GenericRectangle actual, double x, double y, double w, double h) {
    assertArrayEquals(
        new double[] {x, y, w, h},
        new double[] {actual.x, actual.y, actual.width, actual.height},
        EPS);
  }

  private static void line(DepictorLine actual, double x, double y, double u, double v) {
    assertArrayEquals(
        new double[] {x, y, u, v}, new double[] {actual.x1, actual.y1, actual.x2, actual.y2}, EPS);
  }

  @Test
  void incrementalPlacement() {
    assertNull(new Recorder(new StereoMolecule()).simpleValidateView(VIEW, MODE));
    var m = ethanol();
    var d = new Recorder(m);
    bounds(d.simpleCalculateBounds(), -2, -1, 6, 4);
    var fit = d.simpleValidateView(new GenericRectangle(10, 20, 120, 80), MODE);
    assertEquals(4, fit.getScaling(), EPS);
    bounds(d.getBoundingRect(), 58, 52, 24, 16);
    assertNull(d.simpleValidateView(VIEW, 0));
    d.applyTransformation(new DepictorTransformation(0.5, -9, 7));
    bounds(d.getBoundingRect(), 20, 33, 12, 8);
    bounds(d.simpleCalculateBounds(), 20, 33, 12, 8);
    line(new DepictorLine(), 0, 0, 0, 0);
    line(
        new DepictorLine(d.getAtomX(0), d.getAtomY(0), d.getAtomX(1), d.getAtomY(1)),
        20,
        33,
        26,
        41);
    assertSame(m, d.getMolecule());
    for (int i = 0; i < 3; i++) {
      assertEquals(3 * i - 2, m.getAtomX(i), EPS);
      assertEquals(i == 1 ? 3 : -1, m.getAtomY(i), EPS);
    }
  }

  @Test
  void limitingAxisAndFractionalBondLength() {
    var d = new Recorder(ethanol());
    d.simpleValidateView(new GenericRectangle(0, 0, 12, 40), MODE);
    bounds(d.getBoundingRect(), 0, 16, 12, 8);
    d.simpleValidateView(new GenericRectangle(0, 0, 80, 4), MODE);
    bounds(d.getBoundingRect(), 37, 0, 6, 4);
    d.simpleValidateView(VIEW, cModeInflateToHighResAVBL | (7 * 256 + 128));
    bounds(d.getBoundingRect(), 55.5, 37, 9, 6);
  }

  @Test
  void blendedHighlights() {
    var d = new Recorder(ethanol());
    d.simpleValidateView(VIEW, MODE);
    assertEquals(Color.WHITE, d.getBackgroundColor());
    int[] colors = {0x80000000, 0x00ff0000, 0xff113355};
    d.hiliteAtomBackgrounds(colors, null);
    assertEquals(List.of(new Disk(48, 32, 20, 0x7f7f7f), new Disk(72, 32, 20, 0x113355)), d.disks);
    d.disks.clear();
    d.setForegroundColor(Color.BLUE.getRGB(), Color.YELLOW.getRGB());
    d.hiliteAtomBackgrounds(colors, new float[] {0.25f, 1, 1});
    assertEquals(List.of(new Disk(48, 32, 6, 0x7f7f00), new Disk(72, 32, 24, 0x113355)), d.disks);
    d.disks.clear();
    d.setOverruleColor(Color.BLACK, Color.CYAN);
    assertEquals(Color.CYAN.getRGB(), d.getBackgroundRGB());
    d.hiliteAtomBackgrounds(colors, null);
    assertEquals(0x007f7f, d.disks.get(0).color());
    d.setOverruleColor(0, 0);
    assertEquals(Color.YELLOW, d.getBackgroundColor());
    d.setForegroundColor(null, null);
    assertEquals(Color.WHITE, d.getBackgroundColor());
  }

  @Test
  void labelScaleAndVisibility() {
    var d = new Recorder(ethanol());
    d.simpleValidateView(VIEW, MODE);
    assertEquals(List.of("H", "O"), d.symbols());
    d.setDisplayMode(cDModeNoImplicitHydrogen);
    d.setOverruleColor(0xff115577, 0);
    assertEquals(List.of("O"), d.symbols());
    assertEquals(List.of(new Label("O", 12, 0xff115577)), d.labels);
    d.setAtomLabelAVBL(30);
    d.setFactorTextSize(1.5);
    d.setOverruleColor(Color.BLUE, null);
    assertEquals(List.of("O"), d.symbols());
    assertEquals(List.of(new Label("O", 27, Color.BLUE.getRGB())), d.labels);
    bounds(d.simpleCalculateBounds(), 48, 32, 24, 16);
    d.setOverruleColor(null, null);
    d.setFactorTextSize(1);
    d.setAtomLabelAVBL(0);
    var fresh = new Recorder(ethanol(), cDModeNoImplicitHydrogen);
    fresh.simpleValidateView(VIEW, MODE);
    assertEquals(fresh.symbols(), d.symbols());
    assertEquals(fresh.labels, d.labels);
    d.setDisplayMode(0);
    assertEquals(List.of("H", "O"), d.symbols());
  }

  @Test
  void svgSimpleView() {
    var d = new SVGDepictor(ethanol(), cDModeNoImplicitHydrogen, "ethanol");
    d.setLegacyMode(false);
    d.setOverruleColor(0xff115577, 0);
    assertEquals(4, d.simpleValidateView(VIEW, MODE).getScaling(), EPS);
    bounds(d.getBoundingRect(), 48, 32, 24, 16);
    d.paint(null);
    String svg = d.toString();
    assertEquals("rgb(17,85,119)", SVGDepictor.makeColor(17, 85, 119));
    assertTrue(svg.contains("viewBox=\"0 0 120 80\""));
    assertTrue(svg.contains("fill=\"rgb(17,85,119)\">O</text>"));
    assertFalse(svg.contains(">H</text>"));
    assertTrue(svg.contains("stroke:rgb(17,85,119)"));
  }

  @Test
  void mixedEditorSelection() {
    var text = new TextDrawingObject("MW", 20, 30, 14, 0);
    assertEquals("text", text.getTypeString());
    var arrow = new ReactionArrow();
    arrow.setCoordinates(20, 80, 100, 80);
    var image = new BufferedImage(150, 120, BufferedImage.TYPE_INT_ARGB);
    var g = image.createGraphics();
    try {
      var context =
          new SwingDrawContext(g) {
            public int getSelectionBackgroundRGB() {
              return 0xff174083;
            }
          };
      for (AbstractDrawingObject object : List.of(text, arrow)) {
        int x = object == arrow ? 60 : 22;
        int y = object == arrow ? 80 : 30;
        object.draw(context, null);
        assertTrue(object.contains(x, y));
        assertTrue(object.checkHiliting(x, y));
        object.hilite(context);
        assertEquals(0xff174083, image.getRGB(x, y));
        object.clearHiliting();
        object.translateInit(8, 7);
        object.translate(11, 12);
        object.translate(18, 32);
        object.draw(context, null);
        assertFalse(object.checkHiliting(x, y));
        assertTrue(object.contains(x + 10, y + 25));
        assertFalse(object.contains(x + 10, y + 50));
      }
      assertTrue(arrow.contains(30, 105));
      assertTrue(arrow.contains(110, 105));
    } finally {
      g.dispose();
    }
  }

  @Test
  void headlessText() {
    var image = new BufferedImage(120, 120, BufferedImage.TYPE_INT_ARGB);
    var g = image.createGraphics();
    try {
      var modern = new Depictor2D(ethanol(), cDModeNoImplicitHydrogen);
      modern.simpleValidateView(VIEW, MODE);
      modern.paint(g);
      assertEquals(12, modern.getTextSize());
      var legacy = new Depictor(ethanol(), cDModeNoImplicitHydrogen);
      legacy.simpleValidateView(VIEW, MODE);
      legacy.paint(g);
      assertFalse(hasInk(image, 0, 120));
      legacy.drawString("O", 60, 100);
      assertTrue(hasInk(image, 48, 72));
      assertFalse(hasInk(image, 0, 48));
      assertFalse(hasInk(image, 72, 120));
    } finally {
      g.dispose();
    }
  }

  private static boolean hasInk(BufferedImage image, int start, int end) {
    for (int x = start; x < end; x++)
      for (int y = 80; y < 120; y++) if (image.getRGB(x, y) != 0) return true;
    return false;
  }
}
