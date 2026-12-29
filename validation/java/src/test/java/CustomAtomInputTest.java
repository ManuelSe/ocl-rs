import static com.actelion.research.gui.generic.GenericActionEvent.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.lang.reflect.*;
import java.util.*;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class CustomAtomInputTest {
  private static final boolean PIN = true;

  // Stand in only for the window, canvas and event queue. The builder, controls,
  // graph edit and editor event routing all use production code on the EDT.
  static class Form implements InvocationHandler {
    final List<SwingTextField> fields = new ArrayList<>();
    final List<String> messages = new ArrayList<>();
    final List<EditorEvent> events = new ArrayList<>();
    final Queue<Runnable> queue = new ArrayDeque<>();
    final GenericUIHelper ui;
    final GenericEditorArea area;
    final StereoMolecule mol = new StereoMolecule();
    SwingComboBox radical;
    GenericEventListener<GenericActionEvent> listener;
    GenericDialogCallback done;
    int closed;

    Form() {
      mol.addAtom(6);
      mol.addBond(0, mol.addAtom(6), Molecule.cBondTypeSingle);
      mol.addBond(0, mol.addAtom(6), Molecule.cBondTypeSingle);
      mol.setAtomCustomLabel(0, "old");
      mol.setAtomMapNo(0, 8, false);
      mol.ensureHelperArrays(Molecule.cHelperCIP);
      ui =
          (GenericUIHelper)
              Proxy.newProxyInstance(
                  getClass().getClassLoader(),
                  new Class<?>[] {GenericUIHelper.class, GenericDialog.class, GenericCanvas.class},
                  this);
      area = new GenericEditorArea(mol, 0, ui, (GenericCanvas) ui);
      area.addDrawAreaListener(events::add);
    }

    @SuppressWarnings("unchecked")
    public Object invoke(Object p, Method method, Object[] a) {
      switch (method.getName()) {
        case "createDialog":
          fields.clear();
          listener = (GenericEventListener<GenericActionEvent>) a[1];
          return p;
        case "createTextField":
          var f = new SwingTextField((int) a[0], (int) a[1]);
          fields.add(f);
          return f;
        case "createComboBox":
          radical = new SwingComboBox();
          return radical;
        case "createLabel":
          return new SwingLabel((String) a[0]);
        case "showDialog":
          done = (GenericDialogCallback) a[0];
          return null;
        case "runLater":
          queue.add((Runnable) a[0]);
          return null;
        case "showMessage":
          messages.add((String) a[0]);
          return null;
        case "disposeDialog":
        case "add":
        case "setLayout":
        case "repaint":
          return null;
        default:
          throw new AssertionError(method);
      }
    }

    void open(int atom) {
      area.showCustomAtomDialog(atom, () -> closed++);
    }

    void submit(int action) {
      listener.eventHappened(new GenericActionEvent(ui, action, 0));
      done.onClose();
      while (!queue.isEmpty()) queue.remove().run();
    }

    void edit(String label, String mass) {
      fields.get(0).setText(label);
      fields.get(1).setText(mass);
      submit(WHAT_OK);
    }

    void check(boolean changed) {
      assertEquals(1, closed);
      assertEquals(changed ? 1 : 0, events.size());
      if (changed) assertEquals(EditorEvent.WHAT_MOLECULE_CHANGED, events.get(0).getWhat());
      assertEquals(3, mol.getAllAtoms());
      assertEquals(2, mol.getAllBonds());
      assertEquals(8, mol.getAtomMapNo(0));
      assertEquals(6, mol.getAtomicNo(0));
    }
  }

  private static void verifyMassEncoding(StereoMolecule m, int expected) {
    StereoMolecule decoded = new IDCodeParser(false).getCompactMolecule(m.getIDCode());
    int[] masses = new int[decoded.getAllAtoms()];
    for (int i = 0; i < masses.length; i++) masses[i] = decoded.getAtomMass(i);
    Arrays.sort(masses);
    assertArrayEquals(new int[] {0, 0, expected}, masses);
  }

  @Test
  void negativeMass() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String mass : new String[] {"-1", "-6"}) {
            Form f = new Form();
            f.open(0);
            f.edit("new@C", mass);
            f.check(PIN);
            verifyMassEncoding(f.mol, PIN ? 256 + Integer.parseInt(mass) : 0);
            assertEquals(PIN ? Integer.parseInt(mass) : 0, f.mol.getAtomMass(0));
            assertEquals(PIN ? "new" : "old", f.mol.getAtomCustomLabel(0));
            assertEquals(PIN ? 0 : 1, f.messages.size());
            f.open(-1);
            assertEquals(PIN ? mass : "", f.fields.get(1).getText());
            assertEquals(PIN ? "new@C" : "C", f.fields.get(0).getText());
            f.submit(WHAT_CANCEL);
          }
        });
  }

  @Test
  void invalidHydrogen() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String symbol : new String[] {"H", "D", "T"}) {
            Form f = new Form();
            f.mol.setAtomMass(0, 13);
            f.mol.setAtomCharge(0, 1);
            f.mol.ensureHelperArrays(Molecule.cHelperNeighbours);
            assertEquals(2, f.mol.getOccupiedValence(0));
            f.open(0);
            f.edit("new@" + symbol, "");
            f.check(PIN);
            assertEquals(13, f.mol.getAtomMass(0));
            assertEquals(1, f.mol.getAtomCharge(0));
            assertEquals(PIN ? "new" : "old", f.mol.getAtomCustomLabel(0));
            assertEquals(PIN ? 0 : 1, f.messages.size());
            f.open(-1);
            assertEquals(PIN ? "new@" + symbol : "C", f.fields.get(0).getText());
            f.submit(WHAT_CANCEL);
          }
        });
  }

  @Test
  void isotopeAndLabel() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String mass : new String[] {"", "0", "13"}) {
            Form f = new Form();
            f.mol.setAtomMass(0, 13);
            f.open(0);
            assertEquals("13", f.fields.get(1).getText());
            f.edit("new@C", mass);
            f.check(true);
            assertEquals(mass.equals("13") ? 13 : 0, f.mol.getAtomMass(0));
            verifyMassEncoding(f.mol, mass.equals("13") ? 13 : 0);
            assertEquals("new", f.mol.getAtomCustomLabel(0));
            assertTrue(f.messages.isEmpty());
          }
          for (String isotope : new String[] {"D", "T"}) {
            Form f = new Form();
            f.open(1);
            f.edit(isotope, "");
            assertEquals(1, f.mol.getAtomicNo(1));
            assertEquals(isotope.equals("D") ? 2 : 3, f.mol.getAtomMass(1));
            assertEquals(1, f.events.size());
          }
        });
  }

  @Test
  void valenceAndRadical() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          int[] states = {
            0, Molecule.cAtomRadicalStateD, Molecule.cAtomRadicalStateT, Molecule.cAtomRadicalStateS
          };
          for (int i = 0; i < states.length; i++) {
            Form f = new Form();
            f.open(0);
            f.fields.get(2).setText("3");
            f.radical.setSelectedIndex(i);
            f.edit("C", "13");
            f.check(true);
            assertEquals(3, f.mol.getAtomAbnormalValence(0));
            assertEquals(states[i], f.mol.getAtomRadical(0));
            f.open(0);
            assertEquals(i, f.radical.getSelectedIndex());
            assertEquals("3", f.fields.get(2).getText());
            f.submit(WHAT_CANCEL);
          }
        });
  }

  @Test
  void rejectAndCancel() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String[] input : new String[][] {{"25", ""}, {"x", ""}, {"13", "16"}, {"13", "?"}}) {
            Form f = new Form();
            f.open(0);
            f.fields.get(2).setText(input[1]);
            f.edit("new@C", input[0]);
            f.check(false);
            assertEquals(1, f.messages.size());
            assertEquals("old", f.mol.getAtomCustomLabel(0));
            assertEquals(0, f.mol.getAtomMass(0));
          }
          Form f = new Form();
          var builder = new CustomAtomDialogBuilder(f.ui, f.area, f.mol, 0);
          builder.showDialog(ok -> assertFalse(ok));
          f.fields.get(0).setText("new@O");
          builder.eventHappened(new GenericActionEvent(f.ui, WHAT_CANCEL, 0));
          f.done.onClose();
          assertEquals(6, f.mol.getAtomicNo(0));
          assertEquals("old", f.mol.getAtomCustomLabel(0));
          new CustomAtomDialogBuilder(f.ui, f.area, 7, 15, -1, Molecule.cAtomRadicalStateD, "tag");
          assertEquals("tag@N", f.fields.get(0).getText());
          assertEquals("15", f.fields.get(1).getText());
          assertEquals(1, f.radical.getSelectedIndex());
        });
  }
}
