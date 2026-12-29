import static com.actelion.research.gui.clipboard.ClipboardFormat.*;
import static com.actelion.research.gui.clipboard.ClipboardHandler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.clipboard.*;
import java.lang.reflect.Field;
import java.nio.charset.Charset;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
public class ClipboardBlockTest {
  private static final boolean PIN = true;
  private static final List<ClipboardFormat> FORMATS = List.of(NC_CTAB, COM_MDLI_MOLFILE);

  private static StereoMolecule molecule(String name) {
    var m = new SmilesParser().parseMolecule("[13CH3:7][NH3+:4]");
    m.setName(name);
    return m;
  }

  private static Reaction oxidation(int carbons) throws Exception {
    String chain = "C".repeat(carbons);
    return new SmilesParser().parseReaction(chain + "O>>" + chain + "=O");
  }

  private static void check(byte[] block, String record) {
    int offset = 0;
    for (String line : record.split("\\R")) {
      byte[] bytes = line.getBytes();
      assertEquals(bytes.length, block[offset++] & 255);
      assertArrayEquals(bytes, Arrays.copyOfRange(block, offset, offset + bytes.length));
      offset += bytes.length;
    }
    assertEquals(block.length, offset);
  }

  @Test
  void encodedLengths() throws Exception {
    for (String name : new String[] {"café", "α-methoxy", "水"}) {
      if (!Charset.defaultCharset().newEncoder().canEncode(name)) continue;
      boolean shortCount = PIN && name.getBytes().length != name.length();
      for (var f : FORMATS) {
        var m = molecule(name);
        var block = molToRaw(m, f);
        assertEquals(PIN ? name.length() : name.getBytes().length, block[0] & 255);
        if (!shortCount) {
          check(block, new MolfileCreator(m).getMolfile());
          var restored = rawToMol(block, f, true);
          assertEquals(name, restored.getName());
          assertEquals(m.getIDCode(), restored.getIDCode());
        }
        var r = oxidation(2);
        r.getReactant(0).setName(name);
        String text = new RXNFileCreator(r).getRXNfile();
        assertTrue(text.contains(name));
        byte[] reaction = rxnToRaw(r, null, f);
        int offset = 0;
        for (String line : text.split("\\R")) {
          if (line.equals(name)) break;
          offset += 1 + line.getBytes().length;
        }
        assertEquals(PIN ? name.length() : name.getBytes().length, reaction[offset] & 255);
        if (!shortCount) check(reaction, text);
      }
    }
  }

  @Test
  void lengthLimit() {
    for (var f : FORMATS) {
      var m = molecule("H".repeat(256));
      var bytes = molToRaw(m, f);
      if (PIN) assertEquals(0, bytes[0] & 255);
      else assertNull(bytes);
      assertEquals(m.getIDCode(), rawToMol(molToRaw(m, NC_MOLFILE), NC_MOLFILE, true).getIDCode());
    }
  }

  @Test
  void largeReaction() throws Exception {
    var r = oxidation(40);
    String[] lines = new RXNFileCreator(r).getRXNfile().split("\\R");
    assertTrue(lines[3].startsWith(RXNFileCreator.RXN_CODE_TAG));
    int length = lines[3].getBytes().length;
    assertTrue(length > 255);
    for (var f : FORMATS) {
      byte[] block = rxnToRaw(r, null, f);
      if (PIN) {
        int offset = 0;
        for (int i = 0; i < 3; i++) offset += 1 + (block[offset] & 255);
        assertEquals(length & 255, block[offset] & 255);
      } else assertNull(block);
    }
    for (var f : new ClipboardFormat[] {NC_SERIALIZEREACTION, NC_IDCODE, NC_DATAFLAVOR_RXNSMILES}) {
      var copy = rawToRxn(rxnToRaw(r, null, f), f);
      assertEquals(41, copy.getReactant(0).getAllAtoms());
      assertEquals(41, copy.getProduct(0).getAllAtoms());
      for (int i = 0; i < 2; i++)
        assertEquals(r.getMolecule(i).getIDCode(), copy.getMolecule(i).getIDCode());
    }
  }

  @Test
  void exactBoundary() throws Exception {
    for (var f : FORMATS) {
      for (String name : new String[] {"", "H".repeat(127), "H".repeat(128), "H".repeat(255)}) {
        var m = molecule(name);
        var bytes = molToRaw(m, f);
        check(bytes, new MolfileCreator(m).getMolfile());
        var restored = rawToMol(bytes, f, true);
        assertEquals(13, restored.getAtomMass(0));
        assertEquals(1, restored.getAtomCharge(1));
        assertEquals(7, restored.getAtomMapNo(0));
        assertEquals(4, restored.getAtomMapNo(1));
      }
      var r = oxidation(3);
      check(rxnToRaw(r, null, f), new RXNFileCreator(r).getRXNfile());
    }
  }

  // Public reflection target for ClipboardHandler's configured adapter.
  // State is scoped to the test. No native methods or system clipboard calls.
  public static final class Memory {
    static int calls;
    static byte[] record;
    static String format;

    public static boolean isInitOK() {
      return true;
    }

    public static boolean copyReactionToClipboard(byte[] block, byte[] cdx, byte[] serial) {
      calls++;
      record = block;
      return true;
    }

    public static boolean setClipBoardData(String name, byte[] bytes) {
      format = name;
      record = bytes;
      return true;
    }

    public static boolean setClipBoardData(String name, byte[] bytes, boolean flag) {
      return setClipBoardData(name, bytes);
    }

    public static byte[] getClipboardData(String name) {
      return name.equals(format) ? record : null;
    }
  }

  @Test
  void classicAdapter() throws Exception {
    var list = getNativeCliphandlerList();
    Field adapter = ClipboardHandler.class.getDeclaredField("nativeCliphandlerClass");
    Field mode = ClipboardHandler.class.getDeclaredField("compatibilityMode");
    adapter.setAccessible(true);
    mode.setAccessible(true);
    Object prior = adapter.get(null);
    boolean compatibility = mode.getBoolean(null);
    try {
      resetNativeCliphandler();
      setNativeCliphandlerList(new ArrayList<>(List.of(Memory.class.getName())));
      setCompatibilityModeAuto();
      assertTrue(isNativeClipHandler());
      assertSame(Memory.class, adapter.get(null));
      var h = new ClipboardHandler();
      var r = oxidation(3);
      setCompatibilityMode(true);
      assertTrue(h.copyReactionNativeClassic(null, r));
      assertEquals(1, Memory.calls);
      check(Memory.record, new RXNFileCreator(r).getRXNfile());
      assertEquals(PIN, h.copyReactionNativeClassic(null, oxidation(40)));
      assertEquals(PIN ? 2 : 1, Memory.calls);
      assertTrue(h.copyReaction(r));
      assertTrue(h.copyReaction(new RXNFileCreator(r).getRXNfile()));
      assertTrue(h.copyReactionToClipboard(null, r));
      assertEquals(PIN ? 5 : 4, Memory.calls);

      var m = molecule("test");
      var molBytes = molToRaw(m, NC_SERIALIZEMOLECULE);
      assertNotNull(rawToMol(molBytes, NC_SERIALIZEMOLECULE, true));
      assertTrue(setClipBoardData(NC_SERIALIZEMOLECULE.value(), molBytes));
      assertEquals(m.getIDCode(), h.pasteMolecule().getIDCode());
      assertEquals(7, h.pasteMolecule(false, SmilesParser.SMARTS_MODE_IS_SMILES).getAtomMapNo(0));
      assertEquals(1, h.pasteMolecules().size());

      byte[] reactionBytes = rxnToRaw(r, null, NC_SERIALIZEREACTION);
      assertNotNull(rawToRxn(reactionBytes, NC_SERIALIZEREACTION));
      assertTrue(setClipBoardData(NC_SERIALIZEREACTION.value(), reactionBytes));
      assertEquals(1, h.pasteReactionNative().getProducts());
      assertEquals(4, h.pasteReaction().getReactant(0).getAllAtoms());

      useNextnativeCliphandler(false);
      assertTrue(isNativeClipHandler());
      assertSame(Memory.class, adapter.get(null));
      useNextnativeCliphandler(true);
      assertFalse(isNativeClipHandler());
    } finally {
      Memory.calls = 0;
      Memory.record = null;
      Memory.format = null;
      resetNativeCliphandler();
      setNativeCliphandlerList(list);
      adapter.set(null, prior);
      setCompatibilityMode(compatibility);
    }
  }
}
