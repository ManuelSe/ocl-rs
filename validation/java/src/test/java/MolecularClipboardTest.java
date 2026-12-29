import static com.actelion.research.gui.clipboard.ClipboardFormat.*;
import static com.actelion.research.gui.clipboard.ClipboardHandler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.clipboard.ClipboardFormat;
import org.junit.jupiter.api.Test;

class MolecularClipboardTest {
  @Test
  void moleculeFormats() {
    for (var f :
        new ClipboardFormat[] {
          NC_SERIALIZEMOLECULE,
          NC_DATAFLAVOR_SERIALIZEDMOLECULE,
          NC_IDCODE,
          NC_DATAFLAVOR_IDCODE,
          NC_MOLFILE,
          NC_MOLFILE_V3,
          NC_SMILES,
          NC_CTAB,
          COM_MDLI_MOLFILE
        }) {
      String previous = null;
      for (String marker : new String[] {"@", "@@"}) {
        var m = new SmilesParser().parseMolecule("[13CH3:7][C" + marker + "H](F)[NH3+:4]");
        String original = m.getIDCode();
        byte[] data = molToRaw(m, f);
        var restored = rawToMol(data, f, true);
        assertNotNull(restored, f.name());
        assertEquals(original, restored.getIDCode(), f.name());
        assertNotEquals(previous, restored.getIDCode());
        previous = original;
        assertEquals(4, restored.getAllAtoms());
        assertEquals(3, restored.getAllBonds());
        boolean mapping = f != NC_IDCODE && f != NC_DATAFLAVOR_IDCODE && f != NC_SMILES;
        int label = 0, charge = 0;
        for (int i = 0; i < 4; i++) {
          if (restored.getAtomMass(i) == 13) {
            assertEquals(6, restored.getAtomicNo(i));
            assertEquals(mapping ? 7 : 0, restored.getAtomMapNo(i));
            label++;
          }
          if (restored.getAtomCharge(i) == 1) {
            assertEquals(7, restored.getAtomicNo(i));
            assertEquals(mapping ? 4 : 0, restored.getAtomMapNo(i));
            charge++;
          }
        }
        assertEquals(1, label);
        assertEquals(1, charge);
        restored.clear();
        assertEquals(4, m.getAllAtoms());
        assertEquals(original, m.getIDCode());
      }
    }
  }

  @Test
  void sketchAliases() {
    var m = new SmilesParser().parseMolecule("[13CH3:7][NH3+:4]");
    for (var f : new ClipboardFormat[] {NC_SKETCH, COM_MDLI_SKETCHFILE}) {
      var restored = rawToMol(molToRaw(m, f), f, true);
      assertEquals(2, restored.getAllAtoms());
      assertEquals(1, restored.getAllBonds());
      assertEquals(13, restored.getAtomMass(0));
      assertEquals(1, restored.getAtomCharge(1));
      assertEquals(7, restored.getAtomMapNo(0));
      assertEquals(4, restored.getAtomMapNo(1));
    }
  }

  @Test
  void dimensionality() {
    var m = new SmilesParser().parseMolecule("CCO");
    m.setAtomZ(2, 1.5);
    for (var f : new ClipboardFormat[] {NC_IDCODE, NC_DATAFLAVOR_IDCODE}) {
      var bytes = molToRaw(m, f);
      var flat = rawToMol(bytes, f, true);
      var spatial = rawToMol(bytes, f, false);
      assertFalse(flat.is3D());
      assertTrue(spatial.is3D());
      assertEquals(m.getIDCode(), spatial.getIDCode());
      assertEquals(m.getIDCode(), flat.getIDCode());
    }
    assertEquals(1.5, m.getAtomZ(2));
  }

  @Test
  void namesAndMissingData() {
    assertEquals("MDLCT", NC_CTAB.value());
    assertEquals("CF_TEXT", NC_TEXT.toString());
    assertEquals("com.mdli.molfile", COM_MDLI_MOLFILE.value());
    assertNull(rawToMol(null, NC_MOLFILE, true));
    assertNull(molToRaw(null, NC_IDCODE));
    assertNull(rxnToRaw(null, null, NC_CTAB));
  }
}
