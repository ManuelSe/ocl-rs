import static com.actelion.research.gui.editor.GenericEditorArea.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.SwingDrawContext;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class EditorModelTest {
  @Test
  void graphEvents() {
    StereoMolecule m = EditorUndoTest.mol("CO");
    try (var v = new EditorUndoTest.View(m, 0)) {
      var e = v.area;
      assertSame(v, e.getUIHelper());
      assertSame(m, e.getMolecule());
      assertEquals(-1, e.getHiliteAtom());
      assertEquals(-1, e.getHiliteBond());
      assertEquals(DEFAULT_ALLOWED_PSEUDO_ATOMS, e.getAllowedPseudoAtoms());
      e.setAllowedPseudoAtoms(Molecule.cPseudoAtomR);
      assertEquals(Molecule.cPseudoAtomR, e.getAllowedPseudoAtoms());
      assertFalse(e.isAtomColorSupported());
      e.setAtomColorSupported(true);
      assertTrue(e.isAtomColorSupported());
      e.setDisplayMode(AbstractDepictor.cDModeShowMapping);
      assertEquals(AbstractDepictor.cDModeShowMapping, e.getDisplayMode());
      e.setTextSizeFactor(1.1);
      e.setAtomText(new String[] {"A", "B"});
      e.setCustomAtom(6, 13, -1, 0, null);
      e.toolChanged(GenericEditorToolbar.cToolLassoPointer);
      e.setHiliteBondSet(new int[] {0});
      e.moleculeChanged();
      e.moleculeChanged();
      assertTrue(v.events.isEmpty());
      v.paint();
      assertEquals(1, v.events.size());
      assertEquals(EditorEvent.WHAT_MOLECULE_CHANGED, v.events.get(0).getWhat());
      assertFalse(v.events.get(0).isUserChange());
      assertTrue(v.repaints > 0);
      assertEquals(EditorUndoTest.mol("CO").getIDCode(), m.getIDCode());
      List<Integer> keys = new ArrayList<>();
      e.setUnusedKeyEventConsumer(event -> keys.add(event.getKey()));
      e.eventHappened(
          new GenericKeyEvent(GenericKeyEvent.KEY_PRESSED, 'w', false, false, false, false, e));
      assertEquals(List.of((int) 'w'), keys);
      e.setHiliteBondSet(null);
      e.setAtomText(null);
      e.clearAll();
      v.paint();
      assertTrue(v.events.get(1).isUserChange());
    }
  }

  @Test
  void pastePolicy() {
    for (boolean allow : new boolean[] {true, false})
      for (boolean query : new boolean[] {true, false})
        for (boolean empty : new boolean[] {true, false}) {
          StereoMolecule m = empty ? new StereoMolecule() : EditorUndoTest.mol("C");
          try (var v = new EditorUndoTest.View(m, 0)) {
            var e = v.area;
            e.setAllowFragmentChangeOnPasteOrDrop(allow);
            assertFalse(e.addPastedOrDropped(null, null));
            assertFalse(e.addPastedOrDropped(new StereoMolecule(), null));
            StereoMolecule incoming = EditorUndoTest.mol("[15NH4+]");
            incoming.setAtomColor(0, Molecule.cAtomColorRed);
            if (query) incoming.setAtomQueryFeature(0, Molecule.cAtomQFAny, true);
            assertTrue(e.addPastedOrDropped(incoming, new GenericPoint(330, 180)));
            int i = empty ? 0 : 1;
            assertEquals(allow && query, m.isFragment());
            assertEquals(allow && query ? Molecule.cAtomQFAny : 0, m.getAtomQueryFeatures(i));
            assertEquals(15, m.getAtomMass(i));
            assertEquals(1, m.getAtomCharge(i));
            assertEquals(Molecule.cAtomColorNone, m.getAtomColor(i));
            if (!empty) {
              assertFalse(m.isSelectedAtom(0));
              assertTrue(m.isSelectedAtom(1));
            }
            e.setAllowQueryFeatures(false);
            assertEquals(0, m.getAtomQueryFeatures(i));
          }
        }
  }

  @Test
  void arrowSides() {
    try (var v = new EditorUndoTest.View(EditorUndoTest.reactionGraph(), MODE_REACTION)) {
      var e = v.area;
      assertNull(e.getReactionAndDrawings());
      e.setReaction(EditorUndoTest.reaction(true));
      e.paintContent(v.context);
      assertEquals(MODE_MULTIPLE_FRAGMENTS | MODE_REACTION, e.getMode());
      assertNull(e.getReaction().getDrawingObjects());
      assertSame(e.getDrawingObjects(), e.getReactionAndDrawings().getDrawingObjects());
      ReactionArrow arrow = (ReactionArrow) e.getDrawingObjects().get(0);
      assertFalse(arrow.isDeletable());
      for (int f = 0; f < 2; f++) {
        StereoMolecule m = e.getFragments()[f];
        for (int i = 0; i < m.getAllAtoms(); i++)
          assertEquals(f == 1, arrow.isOnProductSide(m.getAtomX(i), m.getAtomY(i)));
      }
    }
  }

  @Test
  void markush() {
    try (var v = new EditorUndoTest.View(new StereoMolecule(), 0)) {
      MarkushStructure markush = new MarkushStructure();
      StereoMolecule core = EditorUndoTest.mol("CC"), group = EditorUndoTest.mol("CF");
      core.setAtomicNo(1, 142);
      group.setAtomicNo(0, 0);
      markush.addCore(core);
      markush.addRGroup(group);
      v.area.setMarkushStructure(markush);
      assertEquals(MODE_MARKUSH_STRUCTURE | MODE_MULTIPLE_FRAGMENTS, v.area.getMode());
      assertEquals(4, v.area.getMolecule().getAllAtoms());
      assertNull(v.area.getReaction());
      MarkushStructure retrieved = v.area.getMarkushStructure();
      assertSame(core, retrieved.getCoreStructure(0));
      assertSame(group, retrieved.getRGroup(0));
      assertEquals(1, retrieved.getCoreCount());
      assertEquals(1, retrieved.getRGroupCount());
    }
  }

  @Test
  void drawingAndTemplates() {
    try (var v = new EditorUndoTest.View(new StereoMolecule(), MODE_DRAWING_OBJECTS)) {
      DrawingObjectList objects = new DrawingObjectList();
      objects.add(new TextDrawingObject("A", 50, 50));
      v.area.setDrawingObjects(objects);
      assertSame(objects, v.area.getDrawingObjects());
      SwingDrawContext palette =
          new SwingDrawContext(v.g) {
            public int getBackgroundRGB() {
              return 0xffffffff;
            }

            public int getSelectionBackgroundRGB() {
              return 0;
            }
          };
      assertEquals(0xff80a4c0, selectionColor(palette));
      assertEquals(0xc0d2e0, chainHiliteColor(palette));
      assertEquals(255, lassoColor(palette) >>> 24);
      assertNotEquals(0xffffff, mapToolColor(palette) & 0xffffff);
    }
    String[][] saved = getReactionQueryTemplates();
    try {
      String code =
          ReactionEncoder.encode(
              EditorUndoTest.reaction(true), true, ReactionEncoder.INCLUDE_DEFAULT);
      setReactionQueryTemplates(new String[][] {{"oxidation", code}});
      assertEquals(
          1, ReactionEncoder.decode(getReactionQueryTemplates()[0][1], true).getProducts());
    } finally {
      setReactionQueryTemplates(saved);
    }
  }
}
