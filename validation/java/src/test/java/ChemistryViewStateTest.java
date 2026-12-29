import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.dnd.ChemistryFlavors;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.*;
import java.awt.Color;
import java.awt.datatransfer.UnsupportedFlavorException;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.util.*;
import javax.swing.*;
import org.junit.jupiter.api.Test;

class ChemistryViewStateTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String smiles) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(42);
    return p.parseMolecule(smiles);
  }

  private static JChemistryView view(boolean reaction) {
    JChemistryView v =
        new JChemistryView(
            reaction ? ExtendedDepictor.TYPE_REACTION : ExtendedDepictor.TYPE_MOLECULES, 0, 0);
    v.setBackground(Color.WHITE);
    v.setForeground(Color.BLACK);
    return v;
  }

  private static void paint(JChemistryView v) {
    v.setSize(500, 240);
    var g = new BufferedImage(500, 240, BufferedImage.TYPE_INT_ARGB).createGraphics();
    try {
      v.paintComponent(g);
    } finally {
      g.dispose();
    }
  }

  @Test
  void disabledBeforeLoad() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean reaction : new boolean[] {true, false}) {
            JChemistryView v = view(reaction);
            new JPanel().add(v);
            assertNull(v.getChemistryBounds());
            assertNull(v.getMoleculeBounds(0));
            if (PIN) assertThrows(NullPointerException.class, () -> v.setEnabled(false));
            else v.setEnabled(false);
            assertFalse(v.isEnabled());
            assertFalse(v.isEditable());
            v.setEditable(true);
            assertFalse(v.canDrop());
            v.setAllowDropOrPasteWhenDisabled(true);
            assertTrue(v.canDrop());
            if (reaction)
              v.setContent(new Reaction(new StereoMolecule[] {mol("CC"), mol("C=C")}, 1));
            else v.setContent(mol("CC"));
            paint(v);
            assertTrue(v.getChemistryBounds().width > 0);
            v.setEnabled(true);
            paint(v);
            assertTrue(v.canDrop());
          }
        });
  }

  @Test
  void detached() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JChemistryView v = new JChemistryView(ExtendedDepictor.TYPE_MOLECULES, 0, 0);
          v.setContent(mol("CO"), new DrawingObjectList());
          v.setForeground(null);
          v.setBackground(null);
          if (PIN) assertThrows(NullPointerException.class, () -> paint(v));
          else {
            paint(v);
            assertTrue(v.getChemistryBounds().width > 0);
            v.setEnabled(false);
            paint(v);
            assertTrue(v.getMoleculeBounds(0).height > 0);
          }
        });
  }

  @Test
  void range() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JChemistryView v = view(false);
          v.setContent(new StereoMolecule[] {mol("CO"), mol("CCN")});
          paint(v);
          if (PIN)
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> v.getMoleculeBounds(-1));
          else assertNull(v.getMoleculeBounds(-1));
          assertNull(v.getMoleculeBounds(2));
          assertNotNull(v.getMoleculeBounds(1));
        });
  }

  @Test
  void union() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JChemistryView v = view(false);
          assertEquals(ExtendedDepictor.TYPE_MOLECULES, v.getChemistryType());
          StereoMolecule left = mol("NCCO"), right = mol("C=C");
          right.translateCoords(10, 1);
          v.setFragmentNoColor(0xff123456);
          v.setDisplayMode(AbstractDepictor.cDModeShowMapping);
          v.setContent(new StereoMolecule[] {left, right}, new DrawingObjectList());
          paint(v);
          var a = v.getMoleculeBounds(0);
          var b = v.getMoleculeBounds(1);
          var both = v.getChemistryBounds();
          assertTrue(a.x + a.width < b.x);
          assertEquals(a.x, both.x, 1e-6);
          assertEquals(b.x + b.width, both.x + both.width, 1e-6);
          assertEquals(Math.min(a.y, b.y), both.y, 1e-6);
          assertEquals(Math.max(a.y + a.height, b.y + b.height), both.y + both.height, 1e-6);
          v.setContent(right);
          paint(v);
          assertNull(v.getMoleculeBounds(1));
          assertEquals(v.getMoleculeBounds(0).width, v.getChemistryBounds().width);
        });
  }

  private static Reaction transfer(JChemistryView v) {
    try {
      return (Reaction)
          v.getReactionTransferable().getTransferData(ChemistryFlavors.DF_SERIALIZED_REACTION);
    } catch (IOException | UnsupportedFlavorException ex) {
      throw new AssertionError(ex);
    }
  }

  @Test
  void reactionTemplate() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JChemistryView v = view(true);
          List<StereoMolecule> changes = new ArrayList<>();
          StructureListener listener = changes::add;
          v.addStructureListener(listener);
          Reaction initial = new Reaction(new StereoMolecule[] {mol("CC"), mol("C=C")}, 1);
          v.setContent(initial, new DrawingObjectList());
          assertTrue(changes.isEmpty());
          paint(v);
          assertEquals(ExtendedDepictor.TYPE_REACTION, v.getChemistryType());
          Reaction copy = transfer(v);
          assertEquals(1, copy.getReactants());
          assertEquals(1, copy.getProducts());
          assertEquals(2, copy.getProduct(0).getBondOrder(0));
          copy.getReactant(0).setAtomMass(0, 13);
          assertEquals(0, initial.getReactant(0).getAtomMass(0));
          Reaction r = new Reaction(new StereoMolecule[] {mol("CCO"), mol("CC=O")}, 1);
          r.setFragment(true);
          String code = ReactionEncoder.encode(r, true, ReactionEncoder.INCLUDE_DEFAULT);
          ActionEvent action =
              new ActionEvent(v, ActionEvent.ACTION_PERFORMED, "Use Template" + code);
          v.actionPerformed(action);
          assertTrue(changes.isEmpty());
          v.setEditable(true);
          v.actionPerformed(action);
          assertEquals(1, changes.size());
          assertNull(changes.get(0));
          assertEquals(3, transfer(v).getProduct(0).getAllAtoms());
          assertFalse(transfer(v).isFragment());
          v.setPasteAndDropOptions(
              JChemistryView.PASTE_AND_DROP_OPTION_ALLOW_FRAGMENT_STATE_CHANGE);
          v.actionPerformed(action);
          assertTrue(transfer(v).isFragment());
          assertEquals(2, changes.size());
          v.removeStructureListener(listener);
          v.informListeners();
          assertEquals(2, changes.size());
        });
  }
}
