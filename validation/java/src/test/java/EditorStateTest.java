import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.gui.editor.GenericEditorArea;
import com.actelion.research.gui.generic.GenericCanvas;
import com.actelion.research.gui.swing.SwingUIHelper;
import java.lang.reflect.Proxy;
import org.junit.jupiter.api.Test;

class EditorStateTest {
  private static final boolean PIN = true;

  private GenericEditorArea area() {
    GenericCanvas canvas =
        (GenericCanvas)
            Proxy.newProxyInstance(
                getClass().getClassLoader(),
                new Class<?>[] {GenericCanvas.class},
                (obj, method, args) -> {
                  assertEquals("repaint", method.getName());
                  return null;
                });
    return new GenericEditorArea(
        new StereoMolecule(),
        0,
        new SwingUIHelper(null) {
          @Override
          public void runLater(Runnable r) {}
        },
        canvas);
  }

  private StereoMolecule mol(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  @Test
  void replace() {
    for (boolean fromReaction : new boolean[] {true, false}) {
      GenericEditorArea e = area();
      if (fromReaction)
        e.setReaction(new Reaction(new StereoMolecule[] {mol("CC"), mol("C=C")}, 1));
      else e.setFragments(new StereoMolecule[] {mol("CC"), mol("O")});
      StereoMolecule next = mol("[15NH4+]");
      e.setMolecule(next);
      assertEquals(0, e.getMode());
      assertNull(e.getReaction());
      assertSame(next, e.getMolecule());
      if (PIN) assertEquals(2, e.getFragments().length);
      else assertNull(e.getFragments());
      e.setReactionMode(true);
      if (PIN) {
        assertEquals(fromReaction ? 4 : 3, next.getAllAtoms());
        assertEquals(2, e.getReaction().getMolecules());
      } else checkNitrogen(e);
    }
  }

  private void checkNitrogen(GenericEditorArea e) {
    assertEquals(1, e.getReaction().getReactants());
    assertEquals(0, e.getReaction().getProducts());
    for (StereoMolecule m :
        new StereoMolecule[] {e.getMolecule(), e.getReaction().getReactant(0)}) {
      assertEquals(1, m.getAllAtoms());
      assertEquals(7, m.getAtomicNo(0));
      assertEquals(15, m.getAtomMass(0));
      assertEquals(1, m.getAtomCharge(0));
    }
  }

  @Test
  void fresh() {
    GenericEditorArea e = area();
    e.setMolecule(mol("[15NH4+]"));
    e.setReactionMode(true);
    checkNitrogen(e);
    e.setReactionMode(false);
    assertNull(e.getReaction());
    e.setReactionMode(true);
    checkNitrogen(e);
  }
}
