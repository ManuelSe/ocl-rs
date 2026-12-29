import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.gui.generic.GenericActionEvent.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.lang.reflect.*;
import java.util.*;
import javax.swing.*;
import org.junit.jupiter.api.Test;

class QueryEditorTest {
  private static final boolean PIN = true;

  private static final class Host implements InvocationHandler {
    final List<SwingComboBox> boxes = new ArrayList<>();
    final Map<String, SwingCheckBox> checks = new HashMap<>();
    SwingTextField field;
    GenericDialogCallback done;
    final List<Boolean> results = new ArrayList<>();
    final GenericUIHelper ui =
        (GenericUIHelper)
            Proxy.newProxyInstance(
                getClass().getClassLoader(),
                new Class<?>[] {GenericUIHelper.class, GenericDialog.class},
                this);

    public Object invoke(Object p, Method m, Object[] a) {
      switch (m.getName()) {
        case "createDialog":
          return p;
        case "createTextField":
          return field = new SwingTextField((int) a[0], (int) a[1]);
        case "createComboBox":
          var box = new SwingComboBox();
          boxes.add(box);
          return box;
        case "createCheckBox":
          var check = new SwingCheckBox((String) a[0]);
          checks.put((String) a[0], check);
          return check;
        case "createLabel":
          return new SwingLabel((String) a[0]);
        case "showDialog":
          done = (GenericDialogCallback) a[0];
          return null;
        case "disposeDialog":
          done.onClose();
          return null;
        case "setLayout":
        case "add":
          return null;
        default:
          throw new AssertionError(m);
      }
    }

    void click(String label) {
      ((JCheckBox) checks.get(label).getComponent()).doClick(0);
    }

    void choose(int index, String value) {
      var box = boxes.get(index);
      box.setSelectedItem(value);
      assertEquals(value, box.getSelectedItem());
    }

    AtomQueryFeatureDialogBuilder atom(StereoMolecule m, int index) {
      var a = new AtomQueryFeatureDialogBuilder(ui, m, index, false);
      a.showDialog(results::add);
      return a;
    }

    BondQueryFeatureDialogBuilder bond(StereoMolecule m) {
      var b = new BondQueryFeatureDialogBuilder(ui, m, 0);
      b.showDialog(results::add);
      return b;
    }

    void close(AtomQueryFeatureDialogBuilder a, int command) {
      a.eventHappened(new GenericActionEvent(ui, command, 0));
      assertEquals(List.of(command == WHAT_OK), results);
    }

    void close(BondQueryFeatureDialogBuilder b, int command) {
      b.eventHappened(new GenericActionEvent(ui, command, 0));
      assertEquals(List.of(command == WHAT_OK), results);
    }
  }

  private static StereoMolecule query(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.setFragment(true);
    return m;
  }

  private static boolean matches(StereoMolecule query, StereoMolecule target) {
    var s = new SSSearcher();
    s.setMol(query, target);
    return s.isFragmentInMolecule();
  }

  private static boolean matches(StereoMolecule q, String smiles) {
    return matches(q, new SmilesParser().parseMolecule(smiles));
  }

  @Test
  void halogens() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean exclude : new boolean[] {false, true}) {
            for (String text : List.of("N,X", "X,N", "N, F, Cl, Br, I", "X, Cl, X, N")) {
              var q = query("C");
              var host = new Host();
              var atom = host.atom(q, 0);
              if (exclude) host.click("Any atomic number");
              host.field.setText(text);
              host.close(atom, WHAT_OK);
              boolean lost = PIN && text.startsWith("X,");
              assertArrayEquals(
                  lost ? new int[] {9, 17, 35, 53} : new int[] {7, 9, 17, 35, 53},
                  q.getAtomList(0));
              assertEquals(exclude, (q.getAtomQueryFeatures(0) & cAtomQFAny) != 0);
              assertEquals(exclude == lost, matches(q, "N"));
              assertEquals(exclude, matches(q, "O"));
              for (String x : List.of("F", "Cl", "Br", "I")) assertEquals(!exclude, matches(q, x));
            }
          }
        });
  }

  private static StereoMolecule fluorinated(int n) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    for (int i = 0; i < n; i++) m.addBond(0, m.addAtom(9), cBondTypeSingle);
    return m;
  }

  @Test
  void electronegativeRanges() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String option : List.of("1 or 2", "1,2, or 3", "2 or 3")) {
            int low = option.startsWith("2") ? 2 : 1, high = option.endsWith("2") ? 2 : 3;
            for (int drawn = 0; drawn <= high; drawn++) {
              var q = fluorinated(drawn);
              q.setFragment(true);
              var host = new Host();
              var atom = host.atom(q, 0);
              host.choose(6, option);
              host.close(atom, WHAT_OK);
              for (int n = 0; n <= 4; n++) {
                boolean allowed = n >= Math.max(low, drawn) && (n <= high || PIN && drawn == high);
                assertEquals(
                    allowed,
                    matches(q, fluorinated(n)),
                    option + " drawn " + drawn + " target " + n);
              }
            }
          }
        });
  }

  @Test
  void highestOxidation() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          StereoMolecule m = new StereoMolecule();
          m.addAtom(76);
          m.setFragment(true);
          long value = 15L << cAtomQFOxidationStateShift;
          m.setAtomQueryFeature(0, value, true);
          var q = new IDCodeParser(false).getCompactMolecule(m.getIDCode());
          assertEquals(value, q.getAtomQueryFeatures(0) & cAtomQFOxidationState);
          var host = new Host();
          if (PIN) assertThrows(IllegalArgumentException.class, () -> host.atom(q, 0));
          else {
            var atom = host.atom(q, 0);
            assertEquals("8", host.boxes.get(9).getSelectedItem());
            host.close(atom, WHAT_OK);
            assertEquals(value, q.getAtomQueryFeatures(0) & cAtomQFOxidationState);
          }
          for (int n : new int[] {3, 4}) {
            var target = new StereoMolecule();
            target.addAtom(76);
            for (int i = 0; i < n; i++) target.addBond(0, target.addAtom(8), cBondTypeDouble);
            target.ensureHelperArrays(cHelperRings);
            assertEquals(2 * n, target.getOxidationState(0));
            assertEquals(n == 4, matches(q, target));
          }
        });
  }

  @Test
  void disabledRingSize() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var q = query("CC");
          var h = new Host();
          var bond = h.bond(q);
          h.choose(1, "is in 6-membered ring");
          h.choose(0, "is not in a ring");
          assertFalse(h.boxes.get(1).getComponent().isEnabled());
          h.close(bond, WHAT_OK);
          int bits = q.getBondQueryFeatures(0);
          assertEquals(cBondQFNotRing, bits & cBondQFRingState);
          assertEquals(PIN ? 6 : 0, (bits & cBondQFRingSize) >> cBondQFRingSizeShift);
          assertEquals(!PIN, matches(q, "CC"));
          assertFalse(matches(q, "C1CCCCC1"));
        });
  }

  @Test
  void cancelAndReopen() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var q = query("CC");
          var h = new Host();
          var a = h.atom(q, 0);
          h.field.setText("N,O");
          h.choose(9, "7");
          h.close(a, WHAT_CANCEL);
          assertNull(q.getAtomList(0));
          assertEquals(0, q.getAtomQueryFeatures(0));
          var b = new Host();
          var bond = b.bond(q);
          b.choose(1, "is in 6-membered ring");
          b.close(bond, WHAT_OK);
          assertTrue(matches(q, "C1CCCCC1"));
          assertFalse(matches(q, "C1CCCC1"));
          assertFalse(matches(q, "CC"));
          var again = new Host();
          var restored = again.bond(q);
          assertEquals("is in 6-membered ring", again.boxes.get(1).getSelectedItem());
          again.choose(0, "is not in a ring");
          again.close(restored, WHAT_CANCEL);
          assertTrue(matches(q, "C1CCCCC1"));
          assertFalse(matches(q, "CC"));
        });
  }

  @Test
  void bridgeBounds() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var q = query("CO");
          var host = new Host();
          var bond = host.bond(q);
          host.click("Is atom bridge between");
          host.choose(2, "2");
          host.choose(3, "4");
          host.choose(2, "1");
          assertEquals("4", host.boxes.get(3).getSelectedItem());
          host.close(bond, WHAT_OK);
          assertEquals(1, q.getBondBridgeMinSize(0));
          assertEquals(4, q.getBondBridgeMaxSize(0));
          assertFalse(matches(q, "CO"));
          assertTrue(matches(q, "CCO"));
          var again = new Host();
          var reopened = again.bond(q);
          assertEquals("1", again.boxes.get(2).getSelectedItem());
          assertEquals("4", again.boxes.get(3).getSelectedItem());
          again.close(reopened, WHAT_OK);
          assertEquals(4, q.getBondBridgeMaxSize(0));
        });
  }
}
