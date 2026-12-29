import static com.actelion.research.chem.dnd.ChemistryFlavors.*;
import static com.actelion.research.gui.clipboard.ClipboardFormat.*;
import static com.actelion.research.gui.clipboard.ClipboardHandler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.gui.dnd.*;
import java.awt.datatransfer.*;
import org.junit.jupiter.api.*;

class ChemicalTransferTest {
  private static final boolean PIN = true;
  private final ClassLoader loader = Thread.currentThread().getContextClassLoader();

  @AfterEach
  void restore() {
    Thread.currentThread().setContextClassLoader(loader);
  }

  private static class MolDrop extends MoleculeDropAdapter {
    StereoMolecule read(DataFlavor f, Object o) throws Exception {
      return createFromDataFlavor(f, o);
    }
  }

  private static class RxDrop extends ReactionDropAdapter {
    Reaction read(DataFlavor f, Object o) throws Exception {
      return createFromDataFlavor(f, o);
    }
  }

  @Test
  void advertisedFormats() throws Exception {
    MolDrop m = new MolDrop();
    RxDrop r = new RxDrop();
    var mt = new MoleculeTransferable(new SmilesParser().parseMolecule("CO"));
    var rt = new ReactionTransferable(new SmilesParser().parseReaction("CO>>C=O"));
    assertTrue(m.isActive());
    assertTrue(r.isActive());
    m.setActive(false);
    assertFalse(m.isActive());
    assertTrue(r.isActive());
    r.setActive(false);
    m.setActive(true);
    assertFalse(r.isActive());
    assertTrue(m.isActive());
    assertArrayEquals(
        new DataFlavor[] {
          DF_SERIALIZED_MOLECULE,
          DF_IDCODE,
          DF_MDLMOLFILEV3,
          DF_MDLMOLFILE,
          DF_SMILES,
          DataFlavor.stringFlavor
        },
        m.getFlavors());
    assertArrayEquals(m.getFlavors(), mt.getTransferDataFlavors());
    assertArrayEquals(
        new DataFlavor[] {DF_SERIALIZED_REACTION, DF_REACTION_SMILES}, r.getFlavors());
    assertArrayEquals(r.getFlavors(), rt.getTransferDataFlavors());
    assertFalse(mt.isDataFlavorSupported(DF_REACTION_SMILES));
    assertFalse(rt.isDataFlavorSupported(DF_SMILES));
    assertThrows(UnsupportedFlavorException.class, () -> mt.getTransferData(DF_REACTION_SMILES));
    assertThrows(UnsupportedFlavorException.class, () -> rt.getTransferData(DF_SMILES));
    assertFalse(rt.isDataFlavorSupported(DataFlavor.stringFlavor));
    assertInstanceOf(String[].class, rt.getTransferData(DataFlavor.stringFlavor));
    assertNull(m.read(DF_MDLMOLFILEV3, 123));
    assertNull(r.read(DF_REACTION_SMILES, 123));
  }

  private static void molecule(StereoMolecule m, boolean mapped) {
    assertNotNull(m);
    assertEquals(4, m.getAllAtoms());
    assertEquals(3, m.getAllBonds());
    int labels = 0, charged = 0;
    for (int i = 0; i < 4; i++) {
      if (m.getAtomMass(i) == 13) {
        labels++;
        assertEquals(6, m.getAtomicNo(i));
        assertEquals(mapped ? 7 : 0, m.getAtomMapNo(i));
      }
      if (m.getAtomCharge(i) == 1) {
        charged++;
        assertEquals(7, m.getAtomicNo(i));
        assertEquals(mapped ? 4 : 0, m.getAtomMapNo(i));
      }
    }
    assertEquals(1, labels);
    assertEquals(1, charged);
  }

  @Test
  void moleculeFlavors() throws Exception {
    var drop = new MolDrop();
    String previous = null;
    for (String parity : new String[] {"@", "@@"}) {
      var source = new SmilesParser().parseMolecule("[13CH3:7][C" + parity + "H](F)[NH3+:4]");
      String id = source.getIDCode();
      assertNotEquals(previous, id);
      previous = id;
      var t = new MoleculeTransferable(source);
      for (var f : t.getTransferDataFlavors()) {
        assertTrue(t.isDataFlavorSupported(f));
        Object o = t.getTransferData(f);
        assertTrue(f.getRepresentationClass().isInstance(o));
        var result = drop.read(f, o);
        if (f.equals(DF_MDLMOLFILEV3) && PIN) {
          assertNull(result);
          continue;
        }
        molecule(
            result,
            f.equals(DF_MDLMOLFILE)
                || f.equals(DF_MDLMOLFILEV3)
                || f.equals(DF_SERIALIZED_MOLECULE));
        assertEquals(id, result.getIDCode());
      }
    }
  }

  @Test
  void v3000Query() throws Exception {
    var source = new SmilesParser().parseMolecule("CN");
    source.setFragment(true);
    source.setAtomList(1, new int[] {7, 8});
    var t = new MoleculeTransferable(source);
    for (var f : new DataFlavor[] {DF_MDLMOLFILE, DF_MDLMOLFILEV3}) {
      boolean v3 = f.equals(DF_MDLMOLFILEV3);
      String text = (String) t.getTransferData(f);
      var format = v3 ? NC_MOLFILE_V3 : NC_MOLFILE;
      assertEquals(new String(molToRaw(source, format)), text);
      var direct = rawToMol(text.getBytes(), format, true);
      assertTrue(direct.isFragment());
      assertArrayEquals(new int[] {7, 8}, direct.getAtomList(1));
      var dropped = new MolDrop().read(f, text);
      if (PIN && v3) {
        assertNull(dropped);
        continue;
      }
      assertNotNull(dropped);
      assertTrue(dropped.isFragment());
      assertArrayEquals(new int[] {7, 8}, dropped.getAtomList(1));
      assertEquals(6, dropped.getAtomicNo(0));
      assertEquals(1, dropped.getBondOrder(0));
    }
  }

  @Test
  void rejectedMolfile() throws Exception {
    var t = new MoleculeTransferable(new SmilesParser().parseMolecule("CO"));
    String text = (String) t.getTransferData(DF_MDLMOLFILE);
    String cut = String.join("\n", java.util.Arrays.copyOf(text.split("\\R"), 5));
    StereoMolecule direct = new StereoMolecule();
    assertFalse(new MolfileParser().parse(direct, cut));
    var partial = new MolDrop().read(DF_MDLMOLFILE, cut);
    if (PIN) {
      assertEquals(1, partial.getAllAtoms());
      assertEquals(0, partial.getAllBonds());
    } else assertNull(partial);
    assertNull(new MolDrop().read(DF_MDLMOLFILEV3, "invalid"));
  }

  private static void reaction(Reaction r) {
    assertNotNull(r);
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    assertEquals(1, r.getCatalysts());
    assertEquals(8, r.getCatalyst(0).getAtomicNo(0));
    for (int i = 0; i < 2; i++) {
      var m = r.getMolecule(i);
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      assertEquals(1 + i, m.getBondOrder(0));
      int c = m.getAtomicNo(0) == 6 ? 0 : 1;
      assertEquals(6, m.getAtomicNo(c));
      assertEquals(13, m.getAtomMass(c));
      assertEquals(8, m.getAtomicNo(1 - c));
      assertEquals(1, m.getAtomMapNo(c));
      assertEquals(2, m.getAtomMapNo(1 - c));
    }
  }

  @Test
  void reactionSmiles() throws Exception {
    var t =
        new ReactionTransferable(
            new SmilesParser().parseReaction("[13CH3:1][OH:2]>O>[13CH2:1]=[O:2]"));
    for (var f : t.getTransferDataFlavors()) {
      Object o = t.getTransferData(f);
      assertTrue(f.getRepresentationClass().isInstance(o));
      reaction(new RxDrop().read(f, o));
      assertEquals(!PIN || !f.equals(DF_REACTION_SMILES), t.isDataFlavorSupported(f));
    }
  }

  @Test
  void serializedCopies() throws Exception {
    var source = new SmilesParser().parseReaction("CO>>C=O");
    var notes = new DrawingObjectList();
    notes.add(new TextDrawingObject("step", 2, 3));
    source.setDrawingObjects(notes);
    var rt = new ReactionTransferable(source);
    var mt = new MoleculeTransferable(source.getReactant(0));
    var local = new Clipboard("local");
    rt.lostOwnership(local, rt);
    mt.lostOwnership(local, mt);
    assertEquals("ReactionTransferable", rt.toString());
    assertEquals("MoleculeTransferable", mt.toString());
    Reaction sent = (Reaction) rt.getTransferData(DF_SERIALIZED_REACTION);
    assertNull(sent.getDrawingObjects());
    assertEquals(1, source.getDrawingObjects().size());
    var received = new RxDrop().read(DF_SERIALIZED_REACTION, sent);
    received.getProduct(0).setAtomicNo(1, 7);
    assertEquals(8, sent.getProduct(0).getAtomicNo(1));
    sent.getProduct(0).setAtomicNo(1, 9);
    assertEquals(8, source.getProduct(0).getAtomicNo(1));
    var mol = (StereoMolecule) mt.getTransferData(DF_SERIALIZED_MOLECULE);
    new MolDrop().read(DF_SERIALIZED_MOLECULE, mol).setAtomicNo(1, 7);
    assertEquals(8, mol.getAtomicNo(1));
    mol.setAtomicNo(1, 9);
    assertEquals(8, source.getReactant(0).getAtomicNo(1));
  }
}
