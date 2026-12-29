import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.ExtendedDepictor;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.gui.JChemistryView;
import java.awt.event.MouseEvent;
import javax.swing.JPanel;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class ChemistryPopupTest {
  private static final boolean PIN = true;

  // Read-only, no drag or drop, no content to save. These cases must never display a menu.
  private static JChemistryView empty(int type) {
    var v = new JChemistryView(type, 0, 0);
    new JPanel().add(v);
    v.setSize(320, 180);
    assertFalse(v.isEditable());
    assertNull(v.getChemistryBounds());
    return v;
  }

  private static void release(JChemistryView view, boolean popup) {
    view.dispatchEvent(
        new MouseEvent(
            view, MouseEvent.MOUSE_RELEASED, 1, 0, 12, 12, 1, popup, MouseEvent.BUTTON3));
  }

  @Test
  void beforeContent() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var v = empty(ExtendedDepictor.TYPE_REACTION);
          release(v, false);
          if (PIN) assertThrows(NullPointerException.class, () -> release(v, true));
          else release(v, true);
          v.setContent(new Reaction());
          release(v, true);
          assertNull(v.getChemistryBounds());
        });
  }

  @Test
  void emptyControls() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var molecules = empty(ExtendedDepictor.TYPE_MOLECULES);
          release(molecules, true);
          molecules.setContent(new StereoMolecule[0]);
          release(molecules, true);
          var reaction = empty(ExtendedDepictor.TYPE_REACTION);
          reaction.setContent(new Reaction());
          release(reaction, true);
          assertNull(molecules.getChemistryBounds());
          assertNull(reaction.getChemistryBounds());
        });
  }
}
