import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.ScaleLabel;
import com.actelion.research.util.ScaleLabelCreator;
import java.util.List;
import org.junit.jupiter.api.Test;

class ScaleOffsetTest {
  private static final boolean PIN = true;

  private void check(double low, int omitted) {
    List<ScaleLabel> labels = ScaleLabelCreator.createLinearLabelList(low, low + 8);
    assertEquals(8 - omitted, labels.size());
    for (int i = omitted; i < 8; i++) {
      ScaleLabel tick = labels.get(i - omitted);
      assertEquals(low + i, tick.value);
      assertEquals(low + i, Double.parseDouble(tick.label));
      assertEquals(i / 8.0, tick.position);
    }
  }

  @Test
  void translated() {
    check(-2147483650d, PIN ? 2 : 0);
    check(-3000000000d, PIN ? 8 : 0);
  }

  @Test
  void ordinary() {
    check(-2147483648d, 0);
    check(-8, 0);
    assertNull(ScaleLabelCreator.createLinearLabelList(1, 1));
    assertNull(ScaleLabelCreator.createLogarithmicLabelList(1, -1));
    List<ScaleLabel> labels = ScaleLabelCreator.createLogarithmicLabelList(0, Math.log10(2));
    assertFalse(labels.isEmpty());
    double last = 0;
    for (ScaleLabel t : labels) {
      assertTrue(t.value > last && t.value <= Math.log10(2));
      assertEquals(Math.log10(Double.parseDouble(t.label)), t.value, 1e-15);
      assertEquals(t.value / Math.log10(2), t.position, 1e-15);
      last = t.value;
    }
    ScaleLabel tick = new ScaleLabel("1", 0.25, 0);
    assertEquals("1", tick.label);
    assertEquals(0.25, tick.position);
    assertEquals(0, tick.value);
  }
}
