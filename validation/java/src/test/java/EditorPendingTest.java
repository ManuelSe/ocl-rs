import static org.junit.jupiter.api.Assertions.assertEquals;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import org.junit.jupiter.api.Test;

class EditorPendingTest {
  private static final boolean PIN = true;

  private static Reaction reaction() {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(19);
    Reaction r = new Reaction();
    r.addReactant(p.parseMolecule("CC"));
    r.addProduct(p.parseMolecule("C=C"));
    return r;
  }

  private static void clearAndUndo(boolean initialPaint) {
    // Use the same helper preparation as EditorUndoTest to isolate the pending layout.
    try (var v = new EditorUndoTest.View(EditorUndoTest.reactionGraph(), 0)) {
      v.area.setReaction(reaction());
      if (initialPaint) v.paint();
      v.area.clearAll();
      v.paint();
      boolean stale = PIN && !initialPaint;
      assertEquals(0, v.area.getMolecule().getAllAtoms());
      assertEquals(stale ? 2 : 0, v.area.getFragments().length);
      assertEquals(stale ? 2 : 0, v.area.getReaction().getMolecules());
      v.shortcut('z');
      v.paint();
      Reaction restored = v.area.getReaction();
      assertEquals(4, v.area.getMolecule().getAllAtoms());
      assertEquals(1, restored.getReactants());
      assertEquals(stale ? 0 : 1, restored.getProducts());
      if (stale) {
        assertEquals(4, restored.getReactant(0).getAllAtoms());
      } else {
        assertEquals(1, restored.getReactant(0).getBondOrder(0));
        assertEquals(2, restored.getProduct(0).getBondOrder(0));
      }
    }
  }

  @Test
  void pendingClear() {
    clearAndUndo(false);
  }

  @Test
  void paintedClear() {
    clearAndUndo(true);
  }

  @Test
  void undoBeforeFirstPaint() {
    try (var v = new EditorUndoTest.View(EditorUndoTest.reactionGraph(), 0)) {
      v.area.setReaction(reaction());
      v.area.clearAll();
      v.shortcut('z');
      v.paint();
      assertEquals(1, v.area.getReaction().getReactants());
      assertEquals(1, v.area.getReaction().getProducts());
      assertEquals(1, v.area.getReaction().getReactant(0).getBondOrder(0));
      assertEquals(2, v.area.getReaction().getProduct(0).getBondOrder(0));
    }
  }

  @Test
  void pendingFragments() {
    try (var v = new EditorUndoTest.View(EditorUndoTest.reactionGraph(), 0)) {
      Reaction r = reaction();
      v.area.setFragments(new StereoMolecule[] {r.getReactant(0), r.getProduct(0)});
      v.area.clearAll();
      v.paint();
      assertEquals(0, v.area.getMolecule().getAllAtoms());
      assertEquals(PIN ? 2 : 0, v.area.getFragments().length);
      v.shortcut('z');
      v.paint();
      assertEquals(4, v.area.getMolecule().getAllAtoms());
      assertEquals(PIN ? 1 : 2, v.area.getFragments().length);
    }
  }
}
