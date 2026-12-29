import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.*;
import java.awt.Color;
import java.awt.GradientPaint;
import java.awt.event.MouseEvent;
import java.util.concurrent.atomic.AtomicInteger;
import javax.swing.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class PaletteModelTest {
  @Test
  void queryState() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var empty = new JEditableStructureView(0, 0);
          assertTrue(empty.isEditable());
          assertEquals(0, empty.getMolecule().getAllAtoms());
          var m = new StereoMolecule();
          m.addAtom(7);
          m.setAtomMass(0, 15);
          m.setAtomCharge(0, 1);
          m.setAtomQueryFeature(0, Molecule.cAtomQFNot0Hydrogen, true);
          var view = new JEditableStructureView(m, 0, 0);
          view.setAllowedPseudoAtoms(Molecule.cPseudoAtomR);
          var events = new AtomicInteger();
          view.addStructureListener(mol -> events.incrementAndGet());
          var shown = view.getMolecule();
          assertNotEquals(0, shown.getAtomQueryFeatures(0));
          view.setAllowQueryFeatures(false);
          assertEquals(0, shown.getAtomQueryFeatures(0));
          view.setAllowQueryFeatures(false);
          view.setAllowQueryFeatures(true);
          assertEquals(1, events.get());
          assertEquals(15, shown.getAtomMass(0));
          assertEquals(1, shown.getAtomCharge(0));
          assertEquals(0, shown.getAtomQueryFeatures(0));
          view.setEnabled(false);
          view.mouseClicked(new MouseEvent(view, MouseEvent.MOUSE_CLICKED, 0, 0, 0, 0, 2, false));
          assertEquals(1, events.get());
        });
  }

  @Test
  @SuppressWarnings("unchecked")
  void selection() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var box = new JComboBoxWithColor();
          box.addItem("N");
          box.addItem("O", Color.RED);
          box.setSelectedIndex(1);
          assertEquals("O", box.getSelectedItemText());
          var item = (ComboBoxColorItem) box.getSelectedItem();
          assertEquals(Color.RED, item.getColor());
          item.getColor(Color.BLUE);
          item.setText("N");
          assertEquals("N", item.getText());
          assertEquals("N", item.toString());
          assertEquals(
              Color.BLUE,
              box.getRenderer()
                  .getListCellRendererComponent(new JList<>(), item, 1, false, false)
                  .getForeground());
        });
  }

  @Test
  void header() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          int[] original = HeaderPaintHelper.getThemeColors();
          try {
            var inactive = (GradientPaint) HeaderPaintHelper.getHeaderPaint(false, 30);
            HeaderPaintHelper.setThemeColors(new int[] {0x80c0ff, 0x004080});
            var paint = (GradientPaint) HeaderPaintHelper.getHeaderPaint(true, 30);
            assertEquals(new Color(0x80c0ff), paint.getColor1());
            assertEquals(new Color(0x004080), paint.getColor2());
            assertEquals(-1, paint.getPoint1().getY(), 0);
            assertEquals(30, paint.getPoint2().getY(), 0);
            assertEquals(
                inactive.getColor1(),
                ((GradientPaint) HeaderPaintHelper.getHeaderPaint(false, 30)).getColor1());
          } finally {
            HeaderPaintHelper.setThemeColors(original);
          }
        });
  }
}
