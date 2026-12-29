import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.io.NativeMDLReactionReader;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class NativeReaderTest {
  private static final boolean PIN = true;
  private boolean negativeSize = true;
  @TempDir Path dir;

  static ByteBuffer data(int n) {
    return ByteBuffer.allocate(n).order(ByteOrder.LITTLE_ENDIAN);
  }

  void file(String name, ByteBuffer b) throws Exception {
    var all = data(4 + b.capacity());
    all.putInt(negativeSize ? -b.capacity() : 0).put(b.array());
    Files.write(dir.resolve(name), all.array());
  }

  void words(String name, int... w) throws Exception {
    var b = data(4 * w.length);
    for (int i : w) b.putInt(i);
    file(name + ".DAT", b);
  }

  // All offsets below are bytes within a little-endian 188-byte DTP entry.
  void entry(ByteBuffer b, int i, String name, int parent, int type, int words, int child) {
    int p = (i - 1) * 188;
    b.position(p);
    b.putInt(i).putInt(i).putInt(parent).putInt(words).putInt(type);
    if (i == 2) {
      b.putInt(p + 24, 1).putInt(p + 28, 1);
    }
    b.position(p + 48);
    b.put(name.getBytes(java.nio.charset.StandardCharsets.US_ASCII));
    if (child > 0) b.putInt(p + 72, 1).putInt(p + 76, child).put(p + 69, (byte) 'M');
    b.putInt(p + 180, 1);
  }

  void make(int start, boolean rxn) throws Exception {
    var dtp = data(188 * (rxn ? 7 : 2));
    entry(dtp, 1, "VARIATION", -2, 0, 1, 2);
    entry(dtp, 2, "DATA", 1, 0, 1, 0);
    var sbf = data(160);
    sbf.put(60, (byte) 'N').putInt(80, 1).putInt(84, 4).putInt(96, 4).putInt(108, 2).putInt(116, 1);
    file("SBFDIR.DAT", sbf);
    words("DR0001", 0, 0, start);
    // Three variation identifiers. A link is a position in the file, not a child identifier.
    int[] v = new int[start + 6];
    for (int i = 0; i < 3; i++) {
      v[start + 2 * i] = i + 1;
      if (i < 2) v[start + 2 * i + 1] = start + 2 * i + 2;
    }
    words("FL0001", v);
    words("DR0002", 0, 0, 1, 3, 5);
    words("FL0002", 0, 11, 0, 22, 0, 33, 0);
    if (rxn) {
      // Negative molecule numbers are reactants, positive ones are products.
      // The three one-atom SEMA records encode carbon, oxygen and nitrogen.
      entry(dtp, 3, "RXNDEF", -2, 3, 0, 0);
      entry(dtp, 4, "SEMA", -1, 1, 0, 0);
      entry(dtp, 5, "CATALYST", 1, -20, 1, 6);
      entry(dtp, 6, "CATALYST_MOL", 5, -6, 1, 0);
      entry(dtp, 7, "COORDS", -1, 2, 0, 0);
      words("DR0005", 0, 0, 1, 3, 5);
      words("FL0005", 0, 1, 0, 2, 0, 3, 0);
      words("DR0006", 0, 0, 1, 3, 5);
      words("FL0006", 0, 1, 0, 2, 0, 3, 0);
      words("DR0007", 0, 0, 1, 4, 7);
      words("FL0007", 0, 1, 0x00050002, 0, 1, 0x00010007, 0, 1, 0x00040006, 0);
      words("DR0003", 0, 0, 1);
      words("FL0003", 0, 2, -1, 2, 0);
      words("DR0004", 0, 0, 1, 5, 9);
      words(
          "FL0004",
          0,
          2,
          0,
          (5 << 25) | (6 << 17),
          0,
          2,
          0,
          (5 << 25) | (8 << 17),
          0,
          2,
          0,
          (5 << 25) | (7 << 17),
          0);
    }
    file("DTPDIR.DAT", dtp);
  }

  void tetra(int marker) throws Exception {
    make(1, true);
    words("DR0004", 0, 0, 1, 7, 7);
    // Four atoms, three bonds, one component. F, Cl and Br all connect to atom 1.
    // The final parity field at that carbon is the only difference between the two records.
    String s =
        "0010"
            + "100011001"
            + "001001001"
            + "00000110000010010001000100100011"
            + "000000000000"
            + "001001001"
            + "00010"
            + (marker == 4 ? "100" : "101")
            + "0000000000000";
    if (s.length() != 96) throw new AssertionError(s.length());
    words(
        "FL0004",
        0,
        4,
        0,
        Integer.parseUnsignedInt(s.substring(0, 32), 2),
        Integer.parseUnsignedInt(s.substring(32, 64), 2),
        Integer.parseUnsignedInt(s.substring(64), 2),
        0,
        2,
        0,
        5 << 25 | 8 << 17,
        0);
    words("DR0007", 0, 0, 1, 7, 7);
    words("FL0007", 0, 4, 0, 0x000a0000, 0xfffbfff7, 0xfffb0009, 0, 1, 0x00010007, 0);
  }

  NativeMDLReactionReader reader() throws Exception {
    return new NativeMDLReactionReader(dir.toString());
  }

  @Test
  void variationOrder() throws Exception {
    for (boolean size : new boolean[] {true, false}) {
      negativeSize = size;
      for (int start : new int[] {1, 2, 5}) {
        make(start, false);
        var r = reader();
        assertArrayEquals(new String[] {"DATA.N"}, r.getFieldNames());
        assertEquals(3, r.getVariationCount(1));
        String[] expected =
            PIN
                ? new String[] {"11", start == 1 ? "33" : null, "22"}
                : new String[] {"11", "22", "33"};
        for (int k : new int[] {1, 0, 2, 1})
          assertArrayEquals(new String[] {expected[k]}, r.getFieldData(0, k));
        assertEquals(PIN && start != 1 ? 2 : 0, r.getPointerErrors());
      }
    }
  }

  @Test
  void reactionPartners() throws Exception {
    make(1, true);
    var r = reader();
    assertEquals(1, r.getReactionCount());
    assertEquals(3, r.getVariationCount(1));
    boolean check =
        PIN && com.actelion.research.chem.ExtendedMolecule.class.desiredAssertionStatus();
    if (check) {
      var failure = assertThrows(AssertionError.class, () -> r.getReaction(0, 0));
      assertEquals("setStereoBondsFromParity", failure.getStackTrace()[0].getMethodName());
      return;
    }
    int[] catalysts = PIN ? new int[] {6, 7, 8} : new int[] {6, 8, 7};
    for (int index : new int[] {1, 2, 0, 2}) {
      var reaction = r.getReaction(0, index);
      assertEquals(1, reaction.getReactants());
      assertEquals(1, reaction.getProducts());
      assertEquals(6, reaction.getReactant(0).getAtomicNo(0));
      assertEquals(8, reaction.getProduct(0).getAtomicNo(0));
      assertEquals(-5, reaction.getReactant(0).getAtomY(0));
      assertEquals(7, reaction.getProduct(0).getAtomX(0));
      assertEquals(1, r.getCatalysts().size());
      assertEquals(catalysts[index], r.getCatalysts().get(0).getAtomicNo(0));
      assertTrue(r.getSolvents().isEmpty());
    }
  }

  @Test
  void importedParity() throws Exception {
    Set<String> codes = new HashSet<>();
    for (int marker : new int[] {4, 5}) {
      tetra(marker);
      var r = reader();
      if (PIN && com.actelion.research.chem.ExtendedMolecule.class.desiredAssertionStatus()) {
        var failure = assertThrows(AssertionError.class, () -> r.getReaction(0, 0));
        assertEquals("setStereoBondsFromParity", failure.getStackTrace()[0].getMethodName());
      } else {
        var m = r.getReaction(0, 0).getReactant(0);
        assertEquals(marker - 3, m.getAtomParity(0));
        codes.add(m.getIDCode());
        assertEquals(marker - 3, m.getAtomParity(0));
        assertEquals(1, m.getStereoCenterCount());
      }
    }
    assertEquals(
        PIN && com.actelion.research.chem.ExtendedMolecule.class.desiredAssertionStatus() ? 0 : 2,
        codes.size());
  }

  @Test
  void directory() throws Exception {
    make(2, false);
    var r = reader();
    assertEquals(1, r.getReactionCount());
    assertEquals(0, r.getPointerErrors());
    assertArrayEquals(new String[] {"DATA.N"}, r.getFieldNames());
    assertArrayEquals(new String[] {"11"}, r.getFieldData(0, 0));
    assertNull(r.getReactantData());
    assertNull(r.getProductData());
    assertNull(r.getCatalystData());
    assertNull(r.getSolventData());
    assertTrue(r.getSolvents().isEmpty());
    assertTrue(r.getCatalysts().isEmpty());
    assertThrows(java.io.IOException.class, () -> r.getReaction(0, 3));
    assertEquals(0, r.getVariationCount(4));
    assertEquals(1, r.getPointerErrors());
  }

  @Test
  void emptyDirectory() throws Exception {
    assertThrows(java.io.IOException.class, () -> new NativeMDLReactionReader(dir.toString()));
    file("DTPDIR.DAT", data(0));
    file("SBFDIR.DAT", data(0));
    var r = reader();
    assertEquals(0, r.getReactionCount());
    assertEquals(0, r.getFieldNames().length);
    assertThrows(java.io.IOException.class, () -> r.getVariationCount(1));
    assertThrows(java.io.IOException.class, () -> r.getReaction(0, 0));
  }
}
