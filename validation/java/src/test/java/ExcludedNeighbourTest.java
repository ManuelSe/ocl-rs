import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.gui.generic.GenericActionEvent.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.lang.reflect.Proxy;
import java.util.*;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class ExcludedNeighbourTest {
  private static final boolean PIN = true;

  private static StereoMolecule query(String smiles, int... exclude) {
    var q = new SmilesParser().parseMolecule(smiles);
    q.setFragment(true);
    for (int atom : exclude) q.setAtomQueryFeature(atom, cAtomQFExcludeGroup, true);
    return q;
  }

  private static void apply(StereoMolecule m, int atom, int choice, String option) {
    List<SwingComboBox> boxes = new ArrayList<>();
    var ui =
        (GenericUIHelper)
            Proxy.newProxyInstance(
                ExcludedNeighbourTest.class.getClassLoader(),
                new Class<?>[] {GenericUIHelper.class, GenericDialog.class},
                (p, method, a) ->
                    switch (method.getName()) {
                      case "createDialog" -> p;
                      case "createCheckBox" -> new SwingCheckBox((String) a[0]);
                      case "createTextField" -> new SwingTextField((int) a[0], (int) a[1]);
                      case "createLabel" -> new SwingLabel((String) a[0]);
                      case "createComboBox" -> {
                        var box = new SwingComboBox();
                        boxes.add(box);
                        yield box;
                      }
                      case "setLayout", "add", "disposeDialog" -> null;
                      default -> throw new AssertionError(method);
                    });
    var editor = new AtomQueryFeatureDialogBuilder(ui, m, atom, true);
    boxes.get(choice).setSelectedItem(option);
    assertEquals(option, boxes.get(choice).getSelectedItem());
    editor.eventHappened(new GenericActionEvent(ui, WHAT_OK, 0));
  }

  private static boolean hit(StereoMolecule q, String smiles) {
    return new SubstructureFilter(q).moleculeQualifies(new SmilesParser().parseMolecule(smiles));
  }

  @Test
  void omittedFluorine() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String option : List.of("exactly 0", "at least 1")) {
            var q = query("CF", 1);
            apply(q, 0, 6, option);
            assertTrue(q.isExcludeGroupAtom(1));
            boolean zero = option.equals("exactly 0");
            for (var m : List.of(q, new IDCodeParser(false).getCompactMolecule(q.getIDCode()))) {
              assertEquals(PIN || zero, hit(m, "C"));
              assertEquals(PIN || !zero, hit(m, "CO"));
              assertEquals(PIN || !zero, hit(m, "OCO"));
              assertFalse(hit(m, "CF"));
              assertFalse(hit(m, "OCF"));
            }
          }
        });
  }

  @Test
  void mixedNeighbours() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var q = query("FCCl", 0);
          apply(q, 1, 6, "exactly 1");
          assertTrue(hit(q, "CCl"));
          assertFalse(hit(q, "FCCl"));
          assertEquals(PIN, hit(q, "OCCl"));
          var two = query("FCCl", 0, 2);
          apply(two, 1, 6, "at least 2");
          assertEquals(PIN, hit(two, "CO"));
          assertTrue(hit(two, "OCO"));
          assertFalse(hit(two, "OC(F)O"));
        });
  }

  @Test
  void multipleSelection() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (int root : new int[] {1, 2}) {
            var q = query("FCCF", 0, 3);
            q.setAtomSelection(1, true);
            q.setAtomSelection(2, true);
            apply(q, root, 6, "at least 1");
            for (int i : new int[] {1, 2})
              assertEquals(
                  PIN ? 0 : cAtomQFNot0ENeighbours, q.getAtomQueryFeatures(i) & cAtomQFENeighbours);
            assertTrue(q.isExcludeGroupAtom(0));
            assertTrue(q.isExcludeGroupAtom(3));
            assertTrue(hit(q, "OCCO"));
            assertEquals(PIN, hit(q, "CCO"));
            assertEquals(PIN, hit(q, "CC"));
            assertFalse(hit(q, "FCCO"));
          }
        });
  }

  @Test
  void bridgeAndRequired() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var ordinary = query("CF");
          apply(ordinary, 0, 6, "at least 1");
          assertEquals(0, ordinary.getAtomQueryFeatures(0) & cAtomQFENeighbours);
          assertTrue(hit(ordinary, "CF"));
          var bridge = query("FCCl", 0);
          bridge.setBondQueryFeature(0, 1 << cBondQFBridgeMinShift, true);
          apply(bridge, 1, 6, "at least 1");
          assertEquals(0, bridge.getAtomQueryFeatures(1) & cAtomQFENeighbours);
          var excludedCarbon = query("CCCl", 0);
          apply(excludedCarbon, 1, 6, "at least 1");
          assertEquals(0, excludedCarbon.getAtomQueryFeatures(1) & cAtomQFENeighbours);
        });
  }

  @Test
  void reactionHintsAndHydrogens() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var q = query("CCO");
          q.setAtomSelection(0, true);
          q.setAtomSelection(1, true);
          apply(q, 0, 11, "Invert reactant configuration");
          for (int i = 0; i < 3; i++)
            assertEquals(
                i == 2 ? 0 : cAtomQFRxnParityInvert,
                q.getAtomQueryFeatures(i) & cAtomQFRxnParityHint);
          apply(q, 1, 7, "1 or 2");
          for (int i = 0; i < 2; i++) {
            assertEquals(cAtomQFRxnParityInvert, q.getAtomQueryFeatures(i) & cAtomQFRxnParityHint);
            assertEquals(
                cAtomQFNot0Hydrogen | cAtomQFNot3Hydrogen,
                q.getAtomQueryFeatures(i) & cAtomQFHydrogen);
          }
          assertEquals(0, q.getAtomQueryFeatures(2));
          assertFalse(hit(q, "CCO"));
          assertTrue(hit(q, "CCCO"));
        });
  }
}
