import static com.actelion.research.gui.VerticalFlowLayout.*;

import com.actelion.research.gui.VerticalFlowLayout;
import java.awt.*;

class VerticalLayoutSweep {
  public static void main(String[] args) {
    int matched = 0, total = 0;
    for (int h : new int[] {LEFT, CENTER, RIGHT})
      for (int v : new int[] {TOP, CENTER, BOTTOM})
        for (boolean fill : new boolean[] {true, false})
          for (int gap : new int[] {0, 4})
            for (int margin : new int[] {0, 3})
              for (int extra : new int[] {0, 8})
                for (boolean hide : new boolean[] {false, true}) {
                  var panel =
                      new Container() {
                        public Insets getInsets() {
                          return new Insets(margin, 2 * margin, 2 * margin, margin);
                        }
                      };
                  var l = new VerticalFlowLayout(h, v, gap, gap, fill);
                  panel.setLayout(l);
                  for (int i = 0; i < 4; i++) {
                    var control = new Component() {};
                    control.setPreferredSize(new Dimension(12 + 2 * i, 10 + i));
                    if (hide && i == 2) control.setVisible(false);
                    panel.add(control);
                  }
                  int width = 3 * margin + 2 * gap + 18 + extra;
                  int height = 3 * margin + 5 * gap + 46 + extra - (hide ? 12 + gap : 0);
                  boolean ok =
                      panel.getPreferredSize().equals(new Dimension(width - extra, height - extra));
                  panel.setSize(width, height);
                  panel.doLayout();
                  int y = margin + gap + (v == TOP ? 0 : v == CENTER ? extra / 2 : extra);
                  for (int i = 0; i < 4; i++)
                    if (!hide || i != 2) {
                      int w = fill ? 18 + extra : 12 + i * 2;
                      int left = 18 + extra - w;
                      int x = 2 * margin + gap + (h == LEFT ? 0 : h == CENTER ? left / 2 : left);
                      ok &=
                          panel.getComponent(i).getBounds().equals(new Rectangle(x, y, w, 10 + i));
                      y += 10 + i + gap;
                    }
                  total++;
                  if (ok) matched++;
                }
    System.out.printf("matched=%d total=%d%n", matched, total);
  }
}
