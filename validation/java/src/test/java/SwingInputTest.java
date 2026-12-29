import static com.actelion.research.gui.generic.GenericActionEvent.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.awt.event.MouseEvent;
import java.util.*;
import javax.swing.*;
import org.junit.jupiter.api.Test;

class SwingInputTest {
  @Test
  void toggle() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var check = new SwingCheckBox("Match stereo");
          var events = new ArrayList<GenericActionEvent>();
          GenericEventListener<GenericActionEvent> consumer = events::add;
          check.addEventConsumer(consumer);
          check.setSelected(true);
          var c = (JCheckBox) check.getComponent();
          assertTrue(c.isSelected());
          assertTrue(events.isEmpty());
          c.doClick(0);
          assertFalse(check.isSelected());
          assertEquals(1, events.size());
          assertEquals(WHAT_STATE_TOGGLED, events.get(0).getWhat());
          assertEquals(0, events.get(0).getValue());
          assertSame(check, events.get(0).getSource());
          check.setEnabled(false);
          c.doClick(0);
          assertFalse(check.isSelected());
          check.setEnabled(true);
          check.removeEventConsumer(consumer);
          c.doClick(0);
          assertTrue(check.isSelected());
          assertEquals(1, events.size());
        });
  }

  @Test
  void choices() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var choice = new SwingComboBox();
          var events = new ArrayList<GenericActionEvent>();
          choice.addEventConsumer(events::add);
          choice.addItem("any");
          choice.addItem("aromatic");
          assertEquals(0, choice.getSelectedIndex());
          choice.setSelectedItem("aromatic");
          choice.setSelectedIndex(1);
          assertEquals("aromatic", choice.getSelectedItem());
          choice.setSelectedItem("custom");
          assertEquals(1, choice.getSelectedIndex());
          choice.setEditable(true);
          choice.setSelectedItem("custom");
          assertEquals(-1, choice.getSelectedIndex());
          assertEquals("custom", choice.getSelectedItem());
          assertEquals(
              List.of(0, 1, -1), events.stream().map(GenericActionEvent::getValue).toList());
          assertTrue(
              events.stream()
                  .allMatch(e -> e.getWhat() == WHAT_ITEM_SELECTED && e.getSource() == choice));
          choice.removeAllItems();
          assertNull(choice.getSelectedItem());
          var field = new SwingTextField(20, 3);
          field.setText("13C\n15N");
          assertEquals("13C\n15N", field.getText());
          var title = new SwingLabel("old");
          title.setText("Isotopes");
          assertEquals("Isotopes", ((JLabel) title.getComponent()).getText());
          var host = new SwingComponent(field.getComponent());
          host.addEventConsumer(events::add);
          host.fireEvent(new GenericActionEvent(host, WHAT_OK, field.getText()));
          assertEquals("13C\n15N", events.get(events.size() - 1).getMessage());
        });
  }

  @Test
  void pointer() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var panel = new JPanel();
          var source = new Object();
          var handler = new SwingMouseHandler(source);
          assertSame(source, handler.getSource());
          List<GenericMouseEvent> events = new ArrayList<>();
          GenericEventListener<GenericMouseEvent> listener = events::add;
          handler.addListener(listener);
          int mod = MouseEvent.SHIFT_DOWN_MASK | MouseEvent.CTRL_DOWN_MASK;
          handler.mouseEntered(
              new MouseEvent(panel, MouseEvent.MOUSE_ENTERED, 0, 0, 0, 0, 0, false));
          handler.mouseMoved(new MouseEvent(panel, MouseEvent.MOUSE_MOVED, 0, 0, 1, 2, 0, false));
          handler.mousePressed(
              new MouseEvent(
                  panel,
                  MouseEvent.MOUSE_PRESSED,
                  0,
                  mod | MouseEvent.BUTTON1_DOWN_MASK,
                  3,
                  4,
                  1,
                  false,
                  1));
          handler.mouseDragged(
              new MouseEvent(
                  panel,
                  MouseEvent.MOUSE_DRAGGED,
                  0,
                  mod | MouseEvent.BUTTON1_DOWN_MASK,
                  5,
                  6,
                  0,
                  false));
          handler.mouseReleased(
              new MouseEvent(panel, MouseEvent.MOUSE_RELEASED, 0, mod, 5, 6, 1, false, 1));
          var click = new MouseEvent(panel, MouseEvent.MOUSE_CLICKED, 0, 0, 5, 6, 2, false, 1);
          handler.mouseClicked(click);
          handler.mouseExited(new MouseEvent(panel, MouseEvent.MOUSE_EXITED, 0, 0, 1, 0, 0, false));
          handler.removeListener(listener);
          handler.mouseClicked(click);
          assertEquals(
              List.of(
                  GenericMouseEvent.MOUSE_ENTERED,
                  GenericMouseEvent.MOUSE_MOVED,
                  GenericMouseEvent.MOUSE_PRESSED,
                  GenericMouseEvent.MOUSE_DRAGGED,
                  GenericMouseEvent.MOUSE_RELEASED,
                  GenericMouseEvent.MOUSE_CLICKED,
                  GenericMouseEvent.MOUSE_EXITED),
              events.stream().map(GenericMouseEvent::getWhat).toList());
          var drag = events.get(3);
          assertSame(source, drag.getSource());
          assertEquals(1, drag.getButton());
          assertEquals(5, drag.getX());
          assertEquals(6, drag.getY());
          assertTrue(drag.isShiftDown());
          assertTrue(drag.isControlDown());
          assertFalse(drag.isAltDown());
          assertFalse(drag.isPopupTrigger());
          assertEquals(2, events.get(5).getClickCount());
        });
  }
}
