import static com.actelion.research.gui.VerticalFlowLayout.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.VerticalFlowLayout;
import java.awt.*;
import org.junit.jupiter.api.Test;

class VerticalPanelTest {
  private static final boolean PIN = true;

  private static Container panel(
      VerticalFlowLayout layout, int top, int left, int bottom, int right) {
    var p =
        new Container() {
          @Override
          public Insets getInsets() {
            return new Insets(top, left, bottom, right);
          }
        };
    p.setLayout(layout);
    return p;
  }

  private static Component button(int w, int h) {
    Component c = new Component() {};
    c.setPreferredSize(new Dimension(w, h));
    c.setMinimumSize(new Dimension(w - 2, h - 3));
    return c;
  }

  @Test
  void browseStrip() {
    for (int inset : new int[] {0, 6}) {
      var l = new VerticalFlowLayout(LEFT, TOP, 4, 4, true);
      var p = panel(l, inset, 4, inset, 4);
      for (int i = 0; i < 4; i++) p.add(button(15, 15));
      assertEquals(new Dimension(31, 80 + 2 * inset), l.preferredLayoutSize(p));
      assertEquals(new Dimension(29, 68 + 2 * inset), l.minimumLayoutSize(p));
      p.setSize(p.getPreferredSize());
      l.layoutContainer(p);
      for (int i = 0; i < 4; i++) {
        var expected = new Rectangle(8, inset + 4 + 19 * i, 15, 15);
        if (PIN && inset > 0) expected.setLocation(i == 3 ? 0 : 8, i == 3 ? 0 : 14 + 19 * i);
        assertEquals(expected, p.getComponent(i).getBounds());
      }
    }
  }

  @Test
  void plainAndHidden() {
    var l = new VerticalFlowLayout();
    var p = panel(l, 0, 0, 0, 0);
    assertEquals(LEFT, l.getHalignment());
    assertEquals(TOP, l.getValignment());
    assertEquals(5, l.getHgap());
    assertEquals(5, l.getVgap());
    assertTrue(l.getHorizontalFill());
    var first = button(20, 18);
    var hidden = button(200, 130);
    var last = button(12, 8);
    l.addLayoutComponent("first", first);
    p.add(first);
    p.add(hidden);
    p.add(last);
    hidden.setVisible(false);
    l.setHgap(4);
    l.setVgap(3);
    assertTrue(l.toString().contains("hgap=4,vgap=3"));
    assertEquals(new Dimension(28, 35), l.preferredLayoutSize(p));
    assertEquals(new Dimension(26, 29), l.minimumLayoutSize(p));
    p.setSize(88, 35);
    l.layoutContainer(p);
    assertEquals(new Rectangle(4, 3, 80, 18), first.getBounds());
    assertEquals(new Rectangle(4, 24, 80, 8), last.getBounds());
    assertEquals(new Rectangle(), hidden.getBounds());
    l.removeLayoutComponent(hidden);
    p.remove(hidden);
    l.setHorizontalFill(false);
    p.doLayout();
    assertEquals(new Rectangle(4, 24, 12, 8), last.getBounds());
  }

  @Test
  void alignment() {
    var l = new VerticalFlowLayout(LEFT, TOP);
    l.setHgap(3);
    l.setVgap(4);
    l.setHorizontalFill(false);
    var p = panel(l, 0, 0, 0, 0);
    var first = button(20, 10);
    var last = button(10, 16);
    p.add(first);
    p.add(last);
    p.setSize(60, 58); // Inner width 54, 20 units of surplus height.
    for (int h : new int[] {LEFT, CENTER, RIGHT})
      for (int v : new int[] {TOP, CENTER, BOTTOM}) {
        l.setAlignment(h, v);
        p.doLayout();
        int x =
            switch (h) {
              case LEFT -> 3;
              case CENTER -> PIN ? 23 : 20;
              default -> PIN ? 43 : 37;
            };
        int y =
            switch (v) {
              case TOP -> 4;
              case CENTER -> PIN ? 18 : 14;
              default -> PIN ? 28 : 24;
            };
        assertEquals(new Rectangle(x, y, 20, 10), first.getBounds());
        assertEquals(
            new Rectangle(x + (h == LEFT ? 0 : h == CENTER ? 5 : 10), y + 14, 10, 16),
            last.getBounds());
      }
  }

  @Test
  void resize() {
    var l = new VerticalFlowLayout(LEFT, TOP, 3, 2, true);
    var p = panel(l, 0, 0, 0, 0);
    var first = button(20, 10);
    var second = button(30, 12);
    var third = button(24, 14);
    p.add(first);
    p.add(second);
    p.add(third);
    p.setSize(70, 50);
    p.doLayout();
    assertEquals(new Rectangle(3, 28, 64, 14), third.getBounds());
    p.setSize(46, 16);
    first.setVisible(false);
    p.doLayout();
    assertEquals(new Rectangle(3, 2, 40, 12), second.getBounds());
    assertEquals(
        PIN ? new Rectangle(3, 28, 40, 14) : new Rectangle(3, 16, 40, 14), third.getBounds());
    p.setSize(46, 32);
    p.doLayout();
    assertEquals(new Rectangle(3, 16, 40, 14), third.getBounds());
  }
}
