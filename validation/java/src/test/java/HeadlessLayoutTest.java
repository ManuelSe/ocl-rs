import static info.clearthought.layout.TableLayoutConstants.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.JProgressPanel;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.hidpi.HiDPIHelper;
import com.actelion.research.gui.swing.*;
import info.clearthought.layout.*;
import java.awt.*;
import java.lang.reflect.Proxy;
import java.util.Arrays;
import java.util.List;
import java.util.StringJoiner;
import javax.swing.*;
import org.junit.jupiter.api.Test;

class HeadlessLayoutTest {
  private static Component cell(int w, int h) {
    Component c = new Component() {};
    c.setPreferredSize(new Dimension(w, h));
    c.setMinimumSize(new Dimension(w / 2, h / 2));
    return c;
  }

  private static Container grid(LayoutManager layout, int w, int h) {
    var c = new Container();
    c.setLayout(layout);
    c.setSize(w, h);
    return c;
  }

  @Test
  void mixedUnits() {
    // Remove fixed/preferred/minimum columns and gaps first. The remainder is 120.
    double[] col = {20, PREFERRED, MINIMUM, 0.25, FILL, FILL}, row = {10, FILL};
    var layout = new TableLayout(col, row);
    var container = grid(layout, 190, 80);
    layout.setHGap(2);
    layout.setVGap(4);
    assertEquals(2, layout.getHGap());
    assertEquals(4, layout.getVGap());
    Component[] cells = {cell(2, 2), cell(30, 4), cell(20, 6), cell(8, 8), cell(6, 10), cell(4, 8)};
    for (int i = 0; i < cells.length; i++)
      container.add(cells[i], new TableLayoutConstraints(i, 0));
    var span = cell(16, 4);
    container.add(span, "3,1,5,1");
    layout.layoutContainer(container);
    int[] x = {0, 22, 54, 66, 98, 145}, w = {20, 30, 10, 30, 45, 45};
    for (int i = 0; i < cells.length; i++)
      assertEquals(new Rectangle(x[i], 0, w[i], 10), cells[i].getBounds());
    assertEquals(new Rectangle(66, 14, 124, 66), span.getBounds());
    assertEquals(.5f, layout.getLayoutAlignmentX(container));
    assertEquals(.5f, layout.getLayoutAlignmentY(container));
    assertEquals(
        new Dimension(Integer.MAX_VALUE, Integer.MAX_VALUE), layout.maximumLayoutSize(container));
    cells[1].setPreferredSize(new Dimension(70, 8));
    layout.invalidateLayout(container);
    layout.layoutContainer(container);
    assertEquals(new Rectangle(106, 14, 84, 66), span.getBounds());
    container.setSize(230, 100);
    container.doLayout();
    assertEquals(new Rectangle(106, 14, 124, 86), span.getBounds());
  }

  @Test
  void constraintsAndOrientation() {
    var l = new TableLayout(new double[][] {{50, 60}, {20, 30}});
    var p = grid(l, 110, 50);
    var a = cell(10, 6);
    var b = cell(12, 8);
    var constraint = new TableLayoutConstraints("0 0 leading top");
    p.add(a, constraint);
    p.add(b, "1,1, trailing, bottom");
    constraint.col1 = 1;
    assertEquals("0, 0, 0, 0, leading, top", l.getConstraints(a).toString());
    var returned = l.getConstraints(b);
    returned.col1 = 0;
    assertEquals(1, l.getConstraints(b).col1);
    for (boolean rtl : List.of(false, true)) {
      p.setComponentOrientation(
          rtl ? ComponentOrientation.RIGHT_TO_LEFT : ComponentOrientation.LEFT_TO_RIGHT);
      p.doLayout();
      assertEquals(new Rectangle(rtl ? 100 : 0, 0, 10, 6), a.getBounds());
      assertEquals(new Rectangle(rtl ? 0 : 98, 42, 12, 8), b.getBounds());
    }
    p.setComponentOrientation(ComponentOrientation.LEFT_TO_RIGHT);
    l.setConstraints(a, new TableLayoutConstraints(0, 0, 1, 0, CENTER, CENTER));
    p.doLayout();
    assertEquals(new Rectangle(50, 7, 10, 6), a.getBounds());
    assertThrows(IllegalArgumentException.class, () -> l.setConstraints(a, null));
    assertThrows(
        IllegalArgumentException.class, () -> new TableLayoutConstraints("0,0,sideways,top"));
  }

  @Test
  void editGrid() throws CloneNotSupportedException {
    var l = new TableLayout();
    assertEquals(0, l.getNumColumn());
    assertEquals(0, l.getNumRow());
    l.setColumn(new double[] {10, 20});
    l.setRow(new double[] {12, 24});
    l.setColumn(1, 30);
    l.setRow(1, 40);
    var c = cell(1, 1);
    var span = cell(1, 1);
    l.addLayoutComponent("1,1", c);
    l.addLayoutComponent(span, new TableLayoutConstraints(0, 0, 1, 0));
    l.insertColumn(1, 25);
    l.insertRow(0, 11);
    assertEquals(3, l.getNumColumn());
    assertEquals(3, l.getNumRow());
    assertArrayEquals(new double[] {10, 25, 30}, l.getColumn());
    assertArrayEquals(new double[] {11, 12, 40}, l.getRow());
    l.getColumn()[1] = 0;
    l.getRow()[0] = 0;
    assertEquals(25, l.getColumn(1));
    assertEquals(11, l.getRow(0));
    assertEquals("2, 2, 2, 2, full, full", l.getConstraints(c).toString());
    assertEquals("0, 1, 2, 1, full, full", l.getConstraints(span).toString());
    l.deleteColumn(1);
    l.deleteRow(0);
    assertEquals("TableLayout {{10.0, 30.0}, {12.0, 40.0}}", l.toString());
    assertEquals("1, 1, 1, 1, full, full", l.getConstraints(c).toString());
    assertTrue(l.getInvalidEntry().isEmpty());
    assertTrue(l.getOverlappingEntry().isEmpty());
    l.setConstraints(c, new TableLayoutConstraints());
    assertEquals(1, l.getOverlappingEntry().size());
    var diagnostic = (TableLayout.Entry) l.getOverlappingEntry().getFirst();
    var entry = new TableLayout.Entry(c, new TableLayoutConstraints());
    var copy = (TableLayout.Entry) entry.copy();
    assertNotSame(entry, copy);
    for (var e : List.of(copy, diagnostic)) {
      assertSame(c, e.component);
      assertArrayEquals(new int[] {0, 0}, e.cr2);
      assertEquals("(0, 0, 0, 0, full, full) " + c, e.toString());
    }
    l.deleteColumn(1);
    assertEquals(1, l.getInvalidEntry().size());
    l.removeLayoutComponent(span);
    assertNull(l.getConstraints(span));
    assertTrue(l.getInvalidEntry().isEmpty());
    assertThrows(IllegalArgumentException.class, () -> l.insertColumn(-1, 2));
    assertThrows(IllegalArgumentException.class, () -> l.deleteRow(2));
    assertThrows(IllegalArgumentException.class, () -> l.addLayoutComponent(c, new Object()));
  }

  @Test
  void measureAndAlign() {
    var l = new TableLayout(new double[] {PREFERRED, MINIMUM}, new double[] {PREFERRED, MINIMUM});
    var p = grid(l, 40, 40);
    p.add(cell(26, 18), "0,0");
    p.add(cell(16, 12), "1,1");
    l.setHGap(4);
    l.setVGap(5);
    assertEquals(new Dimension(38, 29), l.preferredLayoutSize(p));
    // Explicit PREFERRED and MINIMUM tracks keep their requested size even at minimum layout size.
    assertEquals(new Dimension(38, 29), l.minimumLayoutSize(p));
    var stack = new SingleFiledLayout();
    var vertical = grid(stack, 70, 50);
    var one = cell(20, 12);
    var two = cell(32, 16);
    stack.addLayoutComponent("first", one);
    vertical.add(one);
    vertical.add(two);
    stack.layoutContainer(vertical);
    assertEquals(new Dimension(32, 33), stack.preferredLayoutSize(vertical));
    assertEquals(new Dimension(16, 19), stack.minimumLayoutSize(vertical));
    assertEquals(new Rectangle(0, 17, 32, 16), two.getBounds());
    var row = new SingleFiledLayout(SingleFiledLayout.ROW);
    vertical.setLayout(row);
    vertical.doLayout();
    assertEquals(new Rectangle(25, 0, 32, 16), two.getBounds());
    assertEquals(new Dimension(57, 16), row.preferredLayoutSize(vertical));
    var full = new SingleFiledLayout(SingleFiledLayout.COLUMN, SingleFiledLayout.FULL, 3);
    vertical.setLayout(full);
    vertical.doLayout();
    assertEquals(new Rectangle(0, 15, 70, 16), two.getBounds());
    full.removeLayoutComponent(two);
    vertical.remove(two);
    assertEquals(new Dimension(20, 12), full.preferredLayoutSize(vertical));
  }

  private static double[] sizes(int[] values) {
    return Arrays.stream(values).mapToDouble(i -> i > 0 ? HiDPIHelper.scale(i) : i).toArray();
  }

  // Keep the builders and Swing components. Substitute an ordinary panel for the modal window.
  private static GenericUIHelper dialog(JPanel panel) {
    return (GenericUIHelper)
        Proxy.newProxyInstance(
            HeadlessLayoutTest.class.getClassLoader(),
            new Class<?>[] {GenericUIHelper.class, GenericDialog.class},
            (p, m, a) ->
                switch (m.getName()) {
                  case "createDialog" -> p;
                  case "createTextField" -> new SwingTextField((int) a[0], (int) a[1]);
                  case "createComboBox" -> new SwingComboBox();
                  case "createCheckBox" -> new SwingCheckBox((String) a[0]);
                  case "createLabel" -> new SwingLabel((String) a[0]);
                  case "setLayout" -> {
                    panel.setLayout(new TableLayout(sizes((int[]) a[0]), sizes((int[]) a[1])));
                    yield null;
                  }
                  case "add" -> {
                    StringJoiner coords = new StringJoiner(",");
                    for (int j = 1; j < a.length; j++) coords.add(a[j].toString());
                    panel.add(((SwingComponent) a[0]).getComponent(), coords.toString());
                    yield null;
                  }
                  default -> throw new AssertionError(m);
                });
  }

  @Test
  void queryEditorGeometry() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (int rows : new int[] {25, 35, 39}) {
            var q = new SmilesParser().parseMolecule("[13CH3]O");
            q.setFragment(true);
            q.setAtomQueryFeature(1, Molecule.cAtomQFNot0Hydrogen, true);
            String before = q.getIDCode();
            var p = new JPanel();
            if (rows == 25) new BondQueryFeatureDialogBuilder(dialog(p), q, 0);
            else new AtomQueryFeatureDialogBuilder(dialog(p), q, 1, rows == 39);
            TableLayout table = (TableLayout) p.getLayout();
            assertEquals(5, table.getNumColumn());
            assertEquals(rows, table.getNumRow());
            assertTrue(table.getInvalidEntry().isEmpty());
            assertTrue(table.getOverlappingEntry().isEmpty());
            int bottom = 0;
            for (Component component : p.getComponents())
              bottom = Math.max(bottom, table.getConstraints(component).row2);
            assertEquals(rows - 2, bottom);
            Dimension pref = table.preferredLayoutSize(p);
            for (int extra : new int[] {0, 65, 0}) {
              p.setSize(pref.width + extra, pref.height);
              p.doLayout();
              Rectangle full = new Rectangle(p.getSize());
              List<Rectangle> used = new java.util.ArrayList<>();
              for (Component component : p.getComponents()) {
                Rectangle r = component.getBounds();
                assertTrue(full.contains(r), r.toString());
                assertTrue(used.stream().noneMatch(r::intersects), r.toString());
                used.add(r);
              }
            }
            assertEquals(before, q.getIDCode());
            assertEquals(13, q.getAtomMass(0));
            assertTrue(q.isFragment());
          }
        });
  }

  @Test
  void progressPanel() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean cancel : List.of(false, true)) {
            var p = new JProgressPanel(cancel);
            var bar = (JProgressBar) p.getComponent(0);
            var label = (JLabel) p.getComponent(1);
            var table = (TableLayout) p.getLayout();
            p.actionPerformed(new java.awt.event.ActionEvent(p, 0, "ignore"));
            assertFalse(bar.isVisible());
            assertFalse(p.threadMustDie());
            p.startProgress("Matching", 0, 20000);
            assertTrue(bar.isVisible());
            assertFalse(bar.isIndeterminate());
            assertEquals(10000, bar.getMaximum());
            p.updateProgress(8000, "C=O");
            p.updateProgress(-2000);
            assertEquals(5000, bar.getValue());
            assertEquals("C=O", label.getText());
            assertEquals("4, 0, 4, 2, full, full", table.getConstraints(label).toString());
            int height = bar.getPreferredSize().height + 60;
            int left = bar.getPreferredSize().width + 8;
            if (cancel) left += p.getComponent(2).getPreferredSize().width;
            for (int extra : new int[] {100, 170, 100}) {
              p.setSize(left + extra, height);
              p.doLayout();
              assertEquals(new Rectangle(left, 0, extra, height), label.getBounds());
              assertEquals(
                  new Rectangle(0, 30, bar.getPreferredSize().width, height - 60), bar.getBounds());
            }
            if (cancel) ((JButton) ((JPanel) p.getComponent(2)).getComponent(0)).doClick(0);
            else p.cancel();
            assertTrue(p.threadMustDie());
            p.initializeThreadMustDie();
            assertFalse(p.threadMustDie());
            p.stopProgress();
            assertFalse(bar.isVisible());
            assertEquals("", label.getText());
            p.startProgress("Reading", 1, 1);
            assertTrue(bar.isIndeterminate());
            p.stopProgress();
            p.showMessage("Done");
            assertEquals("Done", label.getText());
          }
        });
  }
}
