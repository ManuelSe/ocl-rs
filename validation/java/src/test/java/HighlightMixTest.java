import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.generic.*;
import java.lang.reflect.Proxy;
import org.junit.jupiter.api.Test;

class HighlightMixTest {
  private static final boolean PIN = true;
  private static final int RED = 0xffff0000, BLUE = 0xff0000ff;

  // Intercept only one coordinate from the callback. No drawing surface is allocated.
  private static class Sample extends GenericDepictor {
    int rgb, writes, draws;

    Sample(StereoMolecule m, int y, int margin) {
      super(m);
      var loader = getClass().getClassLoader();
      var image =
          (GenericImage)
              Proxy.newProxyInstance(
                  loader,
                  new Class<?>[] {GenericImage.class},
                  (p, method, a) -> {
                    assertEquals("setRGB", method.getName());
                    if (a[0].equals(margin) && a[1].equals(margin + y)) {
                      writes++;
                      rgb = (int) a[2];
                    }
                    return null;
                  });
      mContext =
          (GenericDrawContext)
              Proxy.newProxyInstance(
                  loader,
                  new Class<?>[] {GenericDrawContext.class},
                  (p, method, a) -> {
                    if (method.getName().equals("createARGBImage")) return image;
                    assertEquals("drawImage", method.getName());
                    assertSame(image, a[0]);
                    assertEquals(-margin, ((Number) a[1]).intValue());
                    assertEquals(-margin, ((Number) a[2]).intValue());
                    draws++;
                    return null;
                  });
    }
  }

  private int sample(int gap, int y, int first, int second, float[] radius) {
    var m = new StereoMolecule();
    for (int dy : new int[] {0, gap})
      m.addBond(m.addAtom(0., dy), m.addAtom(20., dy), Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(20, m.getAverageBondLength(), 0);
    Sample s = new Sample(m, y, radius == null ? 12 : 15);
    s.setForegroundColor(0xff000000, 0xffffffff);
    s.hiliteAtomBackgrounds(new int[] {first, 0, second, 0}, radius);
    assertEquals(1, s.writes);
    assertEquals(1, s.draws);
    return s.rgb;
  }

  @Test
  void unsaturated() {
    assertEquals(0xff7f007f, sample(12, 6, RED, BLUE, null));
    assertEquals(0x7f7f007f, sample(18, 9, RED, BLUE, null));
    assertEquals(0x7fff0000, sample(6, 6, RED, 0x00ffffff, null));
    // The float blend of 127/255 black on white truncates one level below ideal gray 128.
    assertEquals(0xff7f7f7f, sample(6, 0, 0x7f000000, 0, null));
    assertEquals(0, sample(12, 12, RED, 0, null));
  }

  @Test
  void overlap() {
    assertEquals(PIN ? 0xffaaaaaa : -1, sample(6, 3, -1, -1, null));
    for (int a : new int[] {RED, BLUE}) {
      int b = a == RED ? BLUE : RED;
      assertEquals(PIN ? 0xff550055 : 0xff7f007f, sample(6, 3, a, b, null));
      assertEquals(PIN ? 0xff710038 : 0xffaa0055, sample(6, a == RED ? 0 : 6, a, b, null));
    }
  }

  @Test
  void zeroRadius() {
    assertEquals(0x99ff0000, sample(6, 6, RED, 0, new float[] {1, 0, 0, 0}));
    for (float r : new float[] {0, .01f}) {
      assertEquals(PIN ? 0 : 0x99ff0000, sample(6, 6, RED, BLUE, new float[] {1, 0, r, 0}));
    }
  }

  private static class LabelExample extends AbstractDepictor<Void> {
    int color, size;

    LabelExample(StereoMolecule m) {
      super(m);
    }

    protected void drawBlackLine(DepictorLine line) {}

    protected void drawDottedLine(DepictorLine line) {}

    protected void drawPolygon(GenericPolygon p) {}

    protected double getLineWidth() {
      return 1;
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

    protected void setLineWidth(double value) {}

    protected void setRGB(int value) {
      color = value & 0xffffff;
    }

    int disk = -1, label = -1;

    protected void fillCircle(double x, double y, double d) {
      disk = color;
    }

    protected void drawString(String text, double x, double y) {
      if ("N".equals(text)) label = color;
    }
  }

  private LabelExample label(int bg, int... colors) {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(0., 0.), m.addAtom(20., 0.), 1);
    m.setAtomicNo(0, 7);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var d = new LabelExample(m);
    d.setForegroundColor(0xff000000, bg);
    d.setAtomHighlightColors(colors, null);
    d.paint(null);
    assertTrue(d.label >= 0);
    return d;
  }

  @Test
  void translucentLabel() {
    var d = label(0xff2f4ff8, 0x01ffffff, 0);
    assertEquals(0x3050f8, d.disk);
    if (PIN) assertEquals(d.disk, d.label);
    else assertNotEquals(d.disk, d.label);
    for (int gray : new int[] {0, 51, 102, 204, 255}) {
      for (int alpha : new int[] {1, 64, 128, 192, 254}) {
        int bg = 0xff000000 | gray * 0x010101;
        int highlight = alpha << 24 | 0xffffff;
        var mixed = label(bg, highlight, 0);
        int expected = gray + ((255 - gray) * alpha + 127) / 255;
        assertEquals(0x010101 * expected, mixed.disk);
        // The same uniform disk supplied as opaque should give the same foreground.
        var opaque = label(bg, 0xff000000 | mixed.disk, 0);
        assertEquals(PIN ? 0x3050f8 : opaque.label, mixed.label);
      }
    }
  }

  @Test
  void ignoredMask() {
    var missing = label(0xff3050f8);
    var partial = label(0xff3050f8, 0xffffffff);
    assertEquals(-1, partial.disk);
    assertNotEquals(0x3050f8, missing.label);
    assertEquals(PIN ? 0x3050f8 : missing.label, partial.label);
  }

  @Test
  void opaqueAndClear() {
    var clear = label(0xff3050f8, 0x00ffffff, 0);
    assertEquals(-1, clear.disk);
    assertNotEquals(0x3050f8, clear.label);
    var opaque = label(0xffffffff, 0xff3050f8, 0);
    assertEquals(0x3050f8, opaque.disk);
    assertEquals(clear.label, opaque.label);
    assertEquals(0x3050f8, label(0xffffffff, 0xffffffff, 0).label);
  }
}
