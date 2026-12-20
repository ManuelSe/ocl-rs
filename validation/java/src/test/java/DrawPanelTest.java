import static com.actelion.research.chem.AbstractDepictor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Depictor2D;
import com.actelion.research.gui.generic.GenericPolygon;
import com.actelion.research.gui.generic.GenericRectangle;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.List;
import org.junit.jupiter.api.Test;

class DrawPanelTest {
  private static final int W = 384, H = 288;
  private static final int WHITE = Color.WHITE.getRGB();
  private static final String HASH =
      "ae7b7855e115a5966d8b1b3f80f254ccc117ec86f9965e202ee2940453837280";

  private static Font face() throws Exception {
    String specified = System.getProperty("ocl.test.font");
    if (specified == null) return new Font(Font.SANS_SERIF, Font.PLAIN, 12);
    byte[] data = Files.readAllBytes(Path.of(specified));
    assertEquals(HASH, HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data)));
    return Font.createFont(Font.TRUETYPE_FONT, new java.io.ByteArrayInputStream(data))
        .deriveFont(12f);
  }

  private record Label(String text, Rectangle ink) {}

  private static class Raster extends Depictor2D {
    final BufferedImage image = new BufferedImage(W, H, BufferedImage.TYPE_INT_RGB);
    final List<Label> labels = new ArrayList<>();
    int polygons, strokes;

    Raster(String input, int flags) {
      super(Runner.parse(input), flags);
    }

    private int[] pixels() {
      return image.getRGB(0, 0, W, H, null, 0, W);
    }

    private Rectangle changed(int[] before, String id) {
      int[] after = pixels();
      Rectangle box = new Rectangle(0, 0, -1, -1);
      for (int i = 0; i < after.length; i++) if (after[i] != before[i]) box.add(i % W, i / W);
      assertTrue(box.width >= 0, id);
      return box;
    }

    @Override
    protected void drawString(String text, double x, double y) {
      var before = pixels();
      super.drawString(text, x, y);
      labels.add(new Label(text, changed(before, text)));
    }

    @Override
    protected void drawPolygon(GenericPolygon p) {
      var before = pixels();
      super.drawPolygon(p);
      var bounds = changed(before, "polygon");
      assertTrue(bounds.width > 0 && bounds.height > 0);
      polygons++;
    }

    @Override
    protected void drawBlackLine(DepictorLine line) {
      strokes++;
      super.drawBlackLine(line);
    }

    Rectangle ink(String text) {
      return labels.stream().filter(l -> l.text.equals(text)).findFirst().orElseThrow().ink;
    }

    void paintAt(int dx, int dy, Font face) {
      var g = image.createGraphics();
      try {
        g.setColor(Color.WHITE);
        g.fillRect(0, 0, W, H);
        g.setColor(Color.BLACK);
        g.setFont(face);
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_OFF);
        g.setRenderingHint(
            RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_OFF);
        var box = new GenericRectangle(24 + dx, 24 + dy, 320, 224);
        validateView(g, box, cModeInflateToMaxAVBL | 64);
        paint(g);
        assertEquals(face.getFontName(), g.getFont().getFontName());
        int count = 0;
        for (int y = 0; y < H; y++)
          for (int x = 0; x < W; x++)
            if (image.getRGB(x, y) != WHITE) {
              assertTrue(
                  x > box.x
                      && x < box.x + box.width - 1
                      && y > box.y
                      && y < box.y + box.height - 1);
              count++;
            }
        assertTrue(count > 0);
      } finally {
        g.dispose();
      }
    }
  }

  @Test
  void isotopeInk() throws Exception {
    var f = face();
    var base = new Raster("[13CH3]O", 0);
    base.paintAt(0, 0, f);
    assertEquals(
        List.of("13", "3", "C", "H", "H", "O"),
        base.labels.stream().map(Label::text).sorted().toList());
    Rectangle carbon = base.ink("C"), mass = base.ink("13"), count = base.ink("3");
    assertTrue(mass.getCenterX() < carbon.getCenterX() && mass.getCenterY() < carbon.getCenterY());
    assertTrue(count.getCenterY() > carbon.getCenterY());
    assertFalse(carbon.intersects(mass));
    var reduced = new Raster("[13CH3]O", cDModeNoImplicitHydrogen);
    reduced.paintAt(0, 0, f);
    assertEquals(
        List.of("13", "C", "O"), reduced.labels.stream().map(Label::text).sorted().toList());
    assertFalse(Arrays.equals(base.pixels(), reduced.pixels()));
  }

  @Test
  void wedges() throws Exception {
    var f = face();
    for (int flags : new int[] {0, cDModeSuppressCIPParity}) {
      var s = new Raster("I[C@](Br)(Cl)F", flags);
      var r = new Raster("I[C@@](Br)(Cl)F", flags);
      s.paintAt(0, 0, f);
      r.paintAt(0, 0, f);
      assertTrue(s.polygons > 0);
      assertEquals(0, r.polygons);
      assertTrue(r.strokes > s.strokes);
      assertFalse(Arrays.equals(s.pixels(), r.pixels()));
      assertEquals(flags == 0, s.labels.stream().anyMatch(l -> l.text.equals("S")));
      assertEquals(flags == 0, r.labels.stream().anyMatch(l -> l.text.equals("R")));
    }
  }

  @Test
  void viewportTranslation() throws Exception {
    var f = face();
    for (String input :
        List.of("[13CH3]O", "I[C@](Br)(Cl)F", "I[C@@](Br)(Cl)F", "CC(=O)[O-]", "C1=CC=CC=C1")) {
      var a = new Raster(input, 0);
      var b = new Raster(input, 0);
      a.paintAt(0, 0, f);
      b.paintAt(16, 24, f);
      for (int i = 0; i < a.getMolecule().getAllAtoms(); i++) {
        assertEquals(a.getAtomX(i) + 16, b.getAtomX(i), 1e-10);
        assertEquals(a.getAtomY(i) + 24, b.getAtomY(i), 1e-10);
      }
      assertArrayEquals(
          a.image.getRGB(0, 0, W - 16, H - 24, null, 0, W - 16),
          b.image.getRGB(16, 24, W - 16, H - 24, null, 0, W - 16),
          input);
    }
  }

  @Test
  void circle() throws Exception {
    var f = face();
    for (int alpha : new int[] {0, 85, 170, 255}) {
      var r = new Raster("CO", 0);
      r.setAtomHighlightColors(new int[] {0, (alpha << 24) | 0x00ff00}, new float[] {0, 1});
      r.paintAt(0, 0, f);
      double x = r.getAtomX(1), y = r.getAtomY(1);
      double radius = .6 * Math.hypot(x - r.getAtomX(0), y - r.getAtomY(0));
      int green = new Color(255 - alpha, 255, 255 - alpha).getRGB();
      if (alpha == 0) {
        var plain = new Raster("CO", 0);
        plain.paintAt(0, 0, f);
        assertArrayEquals(plain.pixels(), r.pixels());
        continue;
      }
      int hits = 0;
      for (int j = 0; j < H; j++)
        for (int i = 0; i < W; i++)
          if (r.image.getRGB(i, j) == green) {
            hits++;
            assertTrue(Math.hypot(i - x, j - y) < radius + 2);
          }
      assertTrue(hits > Math.PI * radius * radius / 2);
      assertTrue(r.ink("O").width > 0);
    }
  }
}
