import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.*;
import com.actelion.research.gui.clipboard.ClipboardHandler;
import java.awt.event.*;
import java.util.*;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class CompoundBatchTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  @Test
  void updateRanges() {
    var model = new DefaultCompoundCollectionModel.Molecule();
    List<String> events = new ArrayList<>();
    CompoundCollectionListener l = (a, b) -> events.add(a + ".." + b);
    model.addCompoundCollectionListener(l);
    List<StereoMolecule> batch = List.of(molecule("CO"), molecule("CCO"));
    model.addMoleculeList(batch);
    model.addCompoundList(batch);
    model.addCompoundList(List.of());
    assertEquals(List.of("0..1", PIN ? "2..1" : "2..3"), events);
    assertSame(batch.get(0), model.getMolecule(2));
    assertSame(batch.get(1), model.getMolecule(3));
    model.removeCompoundCollectionListener(l);
    model.remove(2);
    assertEquals(3, model.getSize());
    assertEquals(2, events.size());
  }

  @Test
  void orderedEdits() {
    CompoundCollectionModel<StereoMolecule> model = new DefaultCompoundCollectionModel.Molecule();
    List<String> events = new ArrayList<>();
    CompoundCollectionListener l = (a, b) -> events.add(a + ".." + b);
    model.addCompoundCollectionListener(l);
    var water = molecule("O");
    var alcohol = molecule("[13CH3:4]O");
    var ether = molecule("COC");
    alcohol.setAtomSelection(0, true);
    alcohol.setAtomColor(0, Molecule.cAtomColorRed);
    model.addCompound(water);
    model.addCompound(0, ether);
    model.addMolecule(1, alcohol);
    assertSame(alcohol, model.getMoleculeForDisplay(1));
    assertEquals(4, model.getMolecule(1).getAtomMapNo(0));
    assertTrue(model.getMolecule(1).isSelectedAtom(0));
    assertEquals(Molecule.cAtomColorRed, model.getMolecule(1).getAtomColor(0));
    model.setMolecule(0, water);
    model.setCompound(2, ether);
    assertSame(water, model.getCompound(0));
    assertSame(ether, model.getMolecule(2));
    model.remove(0);
    assertSame(alcohol, model.getMolecule(0));
    model.setCompoundList(List.of(water));
    model.clear();
    assertEquals(0, model.getSize());
    assertEquals(List.of("0..0", "0..1", "1..2", "0..0", "2..2", "0..2", "0..1", "0..0"), events);
    model.removeCompoundCollectionListener(l);
    model.addMoleculeList(List.of(water));
    assertEquals(8, events.size());
  }

  @Test
  void compactCopies() {
    var compact = new DefaultCompoundCollectionModel.IDCode();
    var named = new DefaultCompoundCollectionModel.IDCodeWithName();
    var nativeModel = new DefaultCompoundCollectionModel.Native();
    String previous = null;
    for (int i = 0; i < 2; i++) {
      var m = molecule("[13CH3:4][C" + (i == 0 ? "@" : "@@") + "H](F)[NH3+]");
      m.setName("sample " + i);
      m.setAtomSelection(0, true);
      m.setAtomColor(0, Molecule.cAtomColorRed);
      String id = m.getIDCode();
      assertNotEquals(previous, id);
      previous = id;
      if (i == 0) {
        compact.addMolecule(0, m);
        named.addMolecule(0, m);
        nativeModel.addMolecule(0, m);
      } else {
        compact.setMolecule(0, m);
        named.setMolecule(0, m);
        nativeModel.setMolecule(0, m);
      }
      assertSame(m, nativeModel.getMolecule(0));
      assertEquals(m.getName(), named.getMolecule(0).getName());
      assertArrayEquals(new String[] {compact.getCompound(0), m.getName()}, named.getCompound(0));
      nativeModel.addCompound(compact.getCompound(0));
      for (var restored :
          List.of(compact.getMolecule(0), named.getMolecule(0), nativeModel.getMolecule(i + 1))) {
        assertNotSame(m, restored);
        assertEquals(id, restored.getIDCode());
        int labels = 0, charges = 0;
        for (int atom = 0; atom < restored.getAllAtoms(); atom++) {
          if (restored.getAtomMass(atom) == 13) labels++;
          if (restored.getAtomCharge(atom) == 1) charges++;
          assertFalse(restored.isSelectedAtom(atom));
          assertEquals(Molecule.cAtomColorNone, restored.getAtomColor(atom));
          assertEquals(0, restored.getAtomMapNo(atom));
        }
        assertEquals(1, labels);
        assertEquals(1, charges);
        restored.setAtomicNo(0, 14);
      }
      assertEquals(id, compact.getMolecule(0).getIDCode());
      assertEquals(id, named.getMolecule(0).getIDCode());
    }
    nativeModel.addCompound(42);
    assertNull(nativeModel.getMolecule(3));
  }

  private static void paste(CompoundCollectionPane<?> pane, StereoMolecule... mols) {
    var handler =
        new ClipboardHandler() {
          @Override
          public ArrayList<StereoMolecule> pasteMolecules() {
            return new ArrayList<>(Arrays.asList(mols));
          }
        };
    pane.setClipboardHandler(handler);
    assertSame(handler, pane.getClipboardHandler());
    pane.actionPerformed(new ActionEvent(pane, ActionEvent.ACTION_PERFORMED, "Paste"));
  }

  @Test
  void pasteOrder() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var model = new DefaultCompoundCollectionModel.IDCodeWithName();
          var pane = new CompoundCollectionPane<>(model, true, 0, 0, 0);
          assertSame(model, pane.getModel());
          pane.setEditable(true);
          pane.setFileSupport(CompoundCollectionPane.FILE_SUPPORT_NONE);
          var first = molecule("CO");
          first.setName("methanol");
          var second = molecule("CCO");
          second.setName("ethanol");
          paste(pane, molecule("O"));
          paste(pane, first, second);
          assertEquals(3, model.getSize());
          assertEquals(1, model.getMolecule(0).getAllAtoms());
          int a = PIN ? 2 : 1;
          assertEquals("methanol", model.getMolecule(a).getName());
          assertEquals(2, model.getMolecule(a).getAllAtoms());
          assertEquals("ethanol", model.getMolecule(3 - a).getName());
          assertEquals(3, model.getMolecule(3 - a).getAllAtoms());
          paste(pane);
          assertEquals(3, model.getSize());
          pane.actionPerformed(new ActionEvent(pane, ActionEvent.ACTION_PERFORMED, "Remove All"));
          assertEquals(0, model.getSize());
        });
  }

  @Test
  void filterAndFragments() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var model = new DefaultCompoundCollectionModel.Molecule();
          var pane = new CompoundCollectionPane<>(model, false, 0, 0, 0);
          pane.setEditable(true);
          var ethanol = molecule("CCO");
          var ether = molecule("COC");
          model.addMoleculeList(
              List.of(molecule("O"), ethanol, molecule("CC"), molecule("CN"), ether));
          var carbonOxygen = molecule("CO");
          carbonOxygen.setFragment(true);
          var filter = new SubstructureFilter(carbonOxygen);
          assertFalse(filter.moleculeQualifies(molecule("C=O")));
          assertTrue(filter.moleculeQualifies(ether));
          pane.setCompoundFilter(filter);
          assertEquals(2, model.getSize());
          assertSame(ethanol, model.getMolecule(0));
          assertSame(ether, model.getMolecule(1));
          paste(pane, molecule("CO"));
          assertFalse(model.getMolecule(2).isFragment());
          pane.setCompoundFilter(null);
          pane.setCreateFragments(true);
          var query = molecule("CN");
          query.setFragment(true);
          query.setAtomList(1, new int[] {7, 8});
          paste(pane, query);
          assertTrue(model.getMolecule(3).isFragment());
          assertArrayEquals(new int[] {7, 8}, model.getMolecule(3).getAtomList(1));
        });
  }
}
