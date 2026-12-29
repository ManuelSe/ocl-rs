import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.editor.GenericEditorArea;
import com.actelion.research.gui.generic.GenericDrawContext;
import com.actelion.research.util.ColorHelper;
import java.awt.Color;
import java.lang.reflect.Proxy;
import org.junit.jupiter.api.Test;

class BrightnessTest {
  private static final boolean PIN = true;
  private static final double HALF_STEP = .5 / 255 + 1e-6;

  private static double level(Color c) {
    return (299 * c.getRed() + 587 * c.getGreen() + 114 * c.getBlue()) / 255000.0;
  }

  @Test
  void channels() {
    assertEquals(1f, ColorHelper.perceivedBrightness((Color) null));
    for (int rgb : new int[] {0xff0000, 0xff00, 255, 0, 0xffffff, 0x133bad}) {
      for (int a : new int[] {0, 1, 127, 255}) {
        int argb = a << 24 | rgb;
        Color c = new Color(argb, true);
        assertEquals(level(c), ColorHelper.perceivedBrightness(argb), 1e-7);
        assertEquals(level(c), ColorHelper.perceivedBrightness(c), 1e-7);
        assertEquals(level(c), ColorHelper.perceivedBrightness(c.getRGBComponents(null)), 1e-7);
      }
    }
  }

  @Test
  void quantization() {
    Color c = new Color(0x41ff8101, true);
    assertEquals(0x417f4000, ColorHelper.darker(c, .5f).getRGB());
    assertEquals(0x41804101, ColorHelper.darker(c.getRGB(), .5f));
    assertEquals(0x41ffff04, ColorHelper.brighter(c.getRGB(), .5f));
    assertEquals(0x41ffff04, ColorHelper.brighter(c, .5f).getRGB());
    assertEquals(0xff7f7f7f, ColorHelper.intermediateColor(Color.BLACK, Color.WHITE, .5f).getRGB());
    assertEquals(0x808080, ColorHelper.intermediateColor(0xff000000, -1, .5f));
    assertEquals(0x808080, ColorHelper.intermediateColor(-1, 0xff000000, .5f));
    assertEquals(0xff8101, ColorHelper.intermediateColor(c.getRGB(), 0, 0));
    assertEquals(0, ColorHelper.intermediateColor(c.getRGB(), 0, 1));
  }

  @Test
  void nonblackTargets() {
    for (int rgb :
        new int[] {0x41ff0000, 0x4100ff00, 0x410000ff, 0x41ff7f01, 0x41010101, 0x41ffffff}) {
      for (int i = 0; i <= 32; i++) {
        float target = i / 32f;
        Color c = ColorHelper.createColor(new Color(rgb, true), target);
        Color packed = new Color(ColorHelper.createColor(rgb, target), true);
        for (Color result : new Color[] {c, packed}) {
          assertEquals(65, result.getAlpha());
          assertEquals(target, level(result), HALF_STEP);
        }
      }
    }
    assertEquals(0x41ff4040, ColorHelper.createColor(0x41ff0000, .299f + .701f / 4));
    assertSame(Color.BLACK, ColorHelper.getContrastColor(Color.BLACK, Color.WHITE));
    assertEquals(0x41000000, ColorHelper.getContrastColor(0x41000000, -1));
  }

  @Test
  void blackTargets() {
    for (int alpha : new int[] {0, 1, 64, 127, 255}) {
      int black = alpha << 24;
      for (int i = 0; i <= 256; i++) {
        float target = i / 256f;
        int gray = PIN ? 0 : (255 * i + 128) / 256;
        int expected = black | gray * 0x010101;
        assertEquals(expected, ColorHelper.createColor(black, target));
        assertEquals(expected, ColorHelper.createColor(new Color(black, true), target).getRGB());
      }
      int expected = black | (PIN ? 0 : 0x4d4d4d);
      assertEquals(expected, ColorHelper.getContrastColor(black, 0xff000000));
      assertEquals(
          expected, ColorHelper.getContrastColor(new Color(black, true), Color.BLACK).getRGB());
    }
  }

  @Test
  void lasso() {
    GenericDrawContext context =
        (GenericDrawContext)
            Proxy.newProxyInstance(
                getClass().getClassLoader(),
                new Class<?>[] {GenericDrawContext.class},
                (p, m, args) -> {
                  assertEquals("getSelectionBackgroundRGB", m.getName());
                  return 0xff000000;
                });
    assertEquals(0xff000000, GenericEditorArea.selectionColor(context));
    int color = GenericEditorArea.lassoColor(context);
    if (PIN) assertEquals(0xff000000, color);
    else assertTrue(color == 0xff595959 || color == 0xffa6a6a6);
  }

  @Test
  void brighterBounds() {
    for (int black : new int[] {0, 0x40000000, 0xff000000}) {
      Color c = new Color(black, true);
      assertEquals(black | 0x030303, ColorHelper.brighter(black, .7f));
      assertEquals(black | 0x030303, ColorHelper.brighter(c, .7f).getRGB());
      float factor = 255f / 256f;
      if (PIN) {
        assertEquals(black | 0x01010100, ColorHelper.brighter(black, factor));
        assertThrows(IllegalArgumentException.class, () -> ColorHelper.brighter(c, factor));
      } else {
        for (float f : new float[] {factor, Math.nextDown(1f)}) {
          assertEquals(black | 0xffffff, ColorHelper.brighter(black, f));
          assertEquals(black | 0xffffff, ColorHelper.brighter(c, f).getRGB());
        }
      }
      assertEquals(black | 0xff, ColorHelper.brighter(black | 1, factor));
    }
  }
}
