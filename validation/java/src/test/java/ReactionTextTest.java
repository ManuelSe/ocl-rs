import static com.actelion.research.gui.clipboard.ClipboardFormat.*;
import static com.actelion.research.gui.clipboard.ClipboardHandler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.clipboard.ClipboardFormat;
import org.junit.jupiter.api.Test;

class ReactionTextTest {
  private static final boolean PIN = true;
  private static final String S = "[13CH3:1][OH:2]>O>[13CH2:1]=[O:2]";

  private static void check(Reaction r, int catalysts) {
    assertNotNull(r);
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    assertEquals(catalysts, r.getCatalysts());
    if (catalysts == 1) assertEquals(8, r.getCatalyst(0).getAtomicNo(0));
    for (int side = 0; side < 2; side++) {
      StereoMolecule m = r.getMolecule(side);
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      int c = m.getAtomicNo(0) == 6 ? 0 : 1;
      assertEquals(6, m.getAtomicNo(c));
      assertEquals(13, m.getAtomMass(c));
      assertEquals(8, m.getAtomicNo(1 - c));
      assertEquals(1, m.getAtomMapNo(c));
      assertEquals(2, m.getAtomMapNo(1 - c));
      assertEquals(side + 1, m.getBondOrder(0));
    }
  }

  @Test
  void plainSmiles() {
    for (String suffix : new String[] {"", "\0"}) {
      var r = rawToRxn((S + suffix).getBytes(), NC_TEXT);
      if (PIN) assertNull(r);
      else check(r, 1);
    }
  }

  @Test
  void embeddedCode() throws Exception {
    var r = new SmilesParser().parseReaction(S);
    for (String text :
        new String[] {new RXNFileCreator(r).getRXNfile(), new RXNFileV3Creator(r).getRXNfile()}) {
      assertTrue(text.contains(RXNFileCreator.RXN_CODE_TAG));
      check(new RXNFileParser().getReaction(text), 1);
      if (PIN)
        assertThrows(
            ArrayIndexOutOfBoundsException.class, () -> rawToRxn(text.getBytes(), NC_TEXT));
      else check(rawToRxn(text.getBytes(), NC_TEXT), 1);
    }
  }

  @Test
  void fileAndCode() throws Exception {
    var r = new SmilesParser().parseReaction(S);
    String plain =
        new RXNFileCreator(r).getRXNfile().replaceFirst("(?m)^OCL_RXN_V1\\.0:[^\\r\\n]*", "");
    check(rawToRxn(plain.getBytes(), NC_TEXT), 0);
    String code =
        ReactionEncoder.encode(
            r, true, ReactionEncoder.INCLUDE_DEFAULT | ReactionEncoder.INCLUDE_CATALYSTS);
    check(rawToRxn(code.getBytes(), NC_TEXT), 1);
    assertNull(rawToRxn(null, NC_TEXT));
    if (!PIN) assertNull(rawToRxn("CCO".getBytes(), NC_TEXT));
  }

  @Test
  void nativeFormats() throws Exception {
    for (ClipboardFormat f :
        new ClipboardFormat[] {
          NC_SERIALIZEREACTION,
          NC_DATAFLAVOR_SERIALIZEDREACTION,
          NC_IDCODE,
          NC_DATAFLAVOR_RXNSMILES,
          NC_CTAB,
          COM_MDLI_MOLFILE
        }) {
      var r = new SmilesParser().parseReaction(S);
      byte[] bytes = rxnToRaw(r, null, f);
      assertNotNull(bytes);
      var decoded = rawToRxn(bytes, f);
      check(decoded, f == NC_IDCODE ? 0 : 1);
      decoded.getReactant(0).setAtomMass(0, 0);
      check(r, 1);
    }
  }
}
