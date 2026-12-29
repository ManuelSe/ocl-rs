import static java.awt.event.MouseEvent.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.*;
import java.awt.Dimension;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.util.ArrayList;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class PruningRangeTest {
  private static final boolean PIN = true;

  private static void range(JPruningBar bar, double lo, double hi) {
    assertEquals(lo, bar.getLowValue(), 0);
    assertEquals(hi, bar.getHighValue(), 0);
    assertTrue(bar.getMinimumValue() <= lo && lo <= hi && hi <= bar.getMaximumValue());
  }

  private static void event(
      PruningBarEvent e, JPruningBar b, int id, double lo, double hi, boolean adjusting) {
    assertSame(b, e.getSource());
    assertEquals(id, e.getID());
    assertEquals(PruningBarEvent.TYPE_DRAGGED, e.getType());
    assertEquals(adjusting, e.isAdjusting());
    assertEquals(lo, e.getLowValue(), 0);
    assertEquals(hi, e.getHighValue(), 0);
  }

  @Test
  void bounds() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var bar = new JPruningBar(-5, 10, true, 19);
          var events = new ArrayList<PruningBarEvent>();
          PruningBarListener collect = events::add;
          bar.addPruningBarListener(collect);
          bar.reset();
          bar.setLowAndHigh(-2, 3, true);
          bar.setLowAndHigh(4, 1, false);
          range(bar, -2, 3);
          assertTrue(events.isEmpty());
          bar.setLowAndHigh(-3, 4, false);
          bar.setHighValue(2);
          bar.setLowValue(-1);
          bar.setLowValue(-1);
          bar.setID(8);
          bar.setMinimumValue(1);
          bar.setMaximumValue(0);
          range(bar, 1, 1);
          bar.setMinAndMax(-2, 6);
          range(bar, -2, 6);
          assertEquals(5, events.size());
          event(events.get(0), bar, 19, -3, 4, false);
          event(events.get(1), bar, 19, -3, 2, false);
          event(events.get(2), bar, 19, -1, 2, false);
          event(events.get(3), bar, 8, 1, 2, false);
          event(events.get(4), bar, 8, 1, 1, false);
          bar.setLowValue(2);
          bar.setHighValue(-1);
          range(bar, 2, 2);
          bar.reset();
          bar.reset();
          bar.firePruningBarChanged();
          assertEquals(9, events.size());
          event(events.get(7), bar, 8, -2, 6, false);
          event(events.get(8), bar, 8, -2, 6, false);
          bar.removePruningBarListener(collect);
          bar.setLowAndHigh(1, 3, false);
          range(bar, 1, 3);
          assertEquals(9, events.size());
        });
  }

  @Test
  void orientation() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var horizontal = new JPruningBar();
          var vertical = new JPruningBar(false);
          range(horizontal, 0, 100);
          range(vertical, 0, 100);
          Dimension[] h = {
            horizontal.getMinimumSize(), horizontal.getPreferredSize(), horizontal.getMaximumSize()
          };
          Dimension[] v = {
            vertical.getMinimumSize(), vertical.getPreferredSize(), vertical.getMaximumSize()
          };
          for (int i = 0; i < h.length; i++)
            assertEquals(new Dimension(h[i].height, h[i].width), v[i]);
          var drag = new PruningBarEvent(vertical, 2, 8, true, 9);
          event(drag, vertical, 9, 2, 8, true);
          var typed =
              new PruningBarEvent(
                  vertical, Double.NaN, 14.5, false, 42, PruningBarEvent.TYPE_TYPED);
          assertEquals(PruningBarEvent.TYPE_TYPED, typed.getType());
          assertTrue(Double.isNaN(typed.getLowValue()));
          assertEquals(14.5, typed.getHighValue());
        });
  }

  private static class Gesture {
    final JPruningBar bar;
    final boolean horizontal;
    final int border, thumb, mid;
    final ArrayList<PruningBarEvent> events = new ArrayList<>();

    Gesture(boolean h) {
      horizontal = h;
      bar = h ? new JPruningBar(true, 7) : new JPruningBar(0, 100, false, 7, true);
      bar.setUseRedColor(!h);
      int width = h ? bar.getPreferredSize().height : bar.getPreferredSize().width;
      mid = width / 2;
      thumb = (h ? bar.getMinimumSize().width : bar.getMinimumSize().height) / 4;
      border = (width - thumb) / 2;
      int length = 100 + 2 * (thumb + border);
      bar.setSize(h ? length : width, h ? width : length);
      bar.setLowAndHigh(20.5, 79.5, true);
      bar.addPruningBarListener(events::add);
      // Initialize the production geometry on a clipped offscreen context.
      var g = new BufferedImage(1, 1, BufferedImage.TYPE_INT_ARGB).createGraphics();
      try {
        if (h) bar.paintComponent(g);
        else bar.update(g);
      } finally {
        g.dispose();
      }
    }

    MouseEvent mouse(int type, int axial, int mod) {
      return new MouseEvent(
          bar, type, 0, mod, horizontal ? axial : mid, horizontal ? mid : axial, 1, false);
    }

    void drag(int from, int delta, int mod) {
      bar.mousePressed(mouse(MOUSE_PRESSED, from, 0));
      bar.mouseDragged(mouse(MOUSE_DRAGGED, from + delta, mod));
      bar.mouseReleased(mouse(MOUSE_RELEASED, from + delta, 0));
    }

    void verify(double lo, double hi) {
      range(bar, lo, hi);
      assertEquals(2, events.size());
      event(events.get(0), bar, 7, lo, hi, true);
      event(events.get(1), bar, 7, lo, hi, false);
    }
  }

  @Test
  void center() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean h : new boolean[] {true, false}) {
            var g = new Gesture(h);
            int center = g.border + g.thumb + 50;
            g.bar.mouseEntered(g.mouse(MOUSE_ENTERED, center, 0));
            g.bar.mouseMoved(g.mouse(MOUSE_MOVED, center, 0));
            g.bar.mouseClicked(g.mouse(MOUSE_CLICKED, center, 0));
            g.bar.mouseExited(g.mouse(MOUSE_EXITED, center, 0));
            assertTrue(g.events.isEmpty());
            g.drag(center, h ? 5 : -5, CTRL_DOWN_MASK);
            g.verify(21, 80);
            var far = new Gesture(h);
            far.drag(center, h ? -90 : 90, 0);
            far.verify(0, 59);
            var near = new Gesture(h);
            near.drag(g.border + 20 + g.thumb / 2, 4, 0);
            near.verify(h ? 24.5 : 20.5, h ? 79.5 : 75.5);
          }
        });
  }

  @Test
  void thumbEdge() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean h : new boolean[] {true, false}) {
            var g = new Gesture(h);
            // Half a pixel inside the first thumb at its cross-axis center.
            g.drag(g.border + 20 + g.thumb, 5, 0);
            if (PIN) g.verify(h ? 25.5 : 15.5, h ? 84.5 : 74.5);
            else g.verify(h ? 25.5 : 20.5, h ? 79.5 : 74.5);
            var end = new Gesture(h);
            end.drag(end.border + 79 + 2 * end.thumb, 5, 0);
            if (PIN) {
              range(end.bar, 20.5, 79.5);
              assertEquals(1, end.events.size());
            } else end.verify(h ? 20.5 : 15.5, h ? 84.5 : 79.5);
          }
        });
  }

  @Test
  void disabledAfterDrag() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var g = new Gesture(true);
          int center = g.border + g.thumb + 50;
          g.drag(center, 3, 0);
          g.verify(23.5, 82.5);
          g.bar.setEnabled(false);
          g.drag(center, 1, 0);
          range(g.bar, 23.5, 82.5);
          assertEquals(PIN ? 3 : 2, g.events.size());
        });
  }
}
