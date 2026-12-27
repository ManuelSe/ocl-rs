import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorBonds;
import com.actelion.research.chem.properties.complexity.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentBitArrayTest {
  private static final boolean PIN = true;

  private static BitArray128 bits(int size) {
    var f = new BitArray128(11);
    if (size > 0) f.setBit(size - 1);
    if (size > 1) f.setBit(0);
    new BitArray128Factory().calculateHash(f);
    return f;
  }

  private static ByteArrayInputStream stream(String s) {
    return new ByteArrayInputStream(s.getBytes(StandardCharsets.UTF_8));
  }

  @Test
  void wordOrientation() {
    var factory = new BitArray128Factory();
    for (int i = 0; i < 128; i++) {
      var f = factory.getNew(i);
      f.setBit(i);
      f.setBit(i);
      long word = Long.MIN_VALUE >>> (i % 64);
      assertEquals(i < 64 ? word : 0, f.getL1());
      assertEquals(i < 64 ? 0 : word, f.getL2());
      assertEquals(1, f.getBitsSet());
      assertEquals(i + 1, f.getSizeAfterLastBitSet());
      assertEquals("0".repeat(i) + "1" + "0".repeat(127 - i), f.toStringBinary());
      assertEquals(f.toStringBinary(), f.toString());
      assertNotEquals(f, null);
      assertNotEquals(f, Long.valueOf(word));
      assertThrowsExactly(RuntimeException.class, f::hashCode);
      factory.calculateHash(f);
      assertDoesNotThrow(
          () -> {
            f.hashCode();
          });
      f.reset();
      assertEquals(i, f.getIndex());
      assertEquals(0, f.getBitsSet());
      assertEquals(0, f.getSizeAfterLastBitSet());
      assertEquals(0, f.getL1());
      assertEquals(0, f.getL2());
    }
  }

  @Test
  void pairUnion() {
    for (int left = 0; left < 128; left++)
      for (int right = 0; right < 128; right++) {
        var a = new BitArray128();
        a.setBit(left);
        var b = new BitArray128();
        b.setBit(right);
        assertEquals(left == right, a.equals(b));
        assertEquals(left == right, a.isOverlap(b));
        a.add(b);
        assertTrue(a.isBitSet(left) && a.isBitSet(right));
        assertEquals(left == right ? 1 : 2, a.getBitsSet());
        assertEquals(Math.max(left, right) + 1, a.getSizeAfterLastBitSet());
        if (left != right) {
          a.unsetBit(Math.min(left, right));
          assertEquals(1, a.getBitsSet());
          assertEquals(Math.max(left, right) + 1, a.getSizeAfterLastBitSet());
        }
      }
  }

  // Fail immediately on an out-of-range probe, instead of waiting for the
  // original increasing int loop to overflow after the last bit is cleared.
  private static class CheckedBits extends BitArray128 {
    @Override
    public boolean isBitSet(int i) {
      if (i < 0 || i >= 128) throw new IndexOutOfBoundsException(Integer.toString(i));
      return super.isBitSet(i);
    }
  }

  @Test
  void sizeTransitions() {
    for (int i = 0; i < 128; i++) {
      var source = bits(i + 1);
      var clone = new BitArray128(source);
      assertEquals(0, clone.getIndex());
      assertEquals(source, clone);
      assertEquals(source.hashCode(), clone.hashCode());
      assertEquals(PIN ? 0 : i + 1, clone.getSizeAfterLastBitSet());
      assertEquals(PIN ? 0 : source.getBitsSet(), clone.getBitsSet());
      assertEquals(!PIN, source.isOverlap(clone));
      assertTrue(clone.isOverlap(source));
      var merged = new BitArray128();
      merged.add(clone);
      assertEquals(!PIN, merged.equals(source));
      var destination = bits(128);
      destination.setIndex(19);
      destination.copyIntoThis(source);
      assertEquals(19, destination.getIndex());
      assertEquals(PIN ? 128 : i + 1, destination.getSizeAfterLastBitSet());
      assertEquals(source.getBitsSet(), destination.getBitsSet());
      source.reset();
      assertTrue(clone.isBitSet(i) && destination.isBitSet(i));
      var raw = new BitArray128();
      raw.setHash(23);
      raw.setL1(clone.getL1());
      raw.setL2(clone.getL2());
      assertEquals(clone, raw);
      assertEquals(PIN ? 0 : i + 1, raw.getSizeAfterLastBitSet());
      if (PIN) assertEquals(23, raw.hashCode());
      else assertThrowsExactly(RuntimeException.class, raw::hashCode);
      raw.setL2(0);
      raw.setL1(0);
      assertEquals(0, raw.getSizeAfterLastBitSet());
      var bounded = new CheckedBits();
      bounded.setBit(0);
      bounded.setBit(i);
      if (PIN)
        assertEquals(
            "128",
            assertThrowsExactly(
                    IndexOutOfBoundsException.class,
                    () -> bounded.unsetBit(bounded.getSizeAfterLastBitSet() - 1))
                .getMessage());
      else bounded.unsetBit(i);
      assertFalse(bounded.isBitSet(i));
      assertEquals(i > 0, bounded.isBitSet(0));
      assertEquals(!PIN && i > 0 ? 1 : 0, bounded.getSizeAfterLastBitSet());
    }
  }

  @Test
  void generatedPairs() {
    var m = new StereoMolecule();
    for (int i = 0; i <= 128; i++) {
      m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    var g = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    g.set(m, 2);
    int pairs = 0;
    for (int root = 0; root < 128; root++) {
      g.generateFragmentsForSingleBond(root);
      var results = g.getFragments(2);
      assertEquals(root == 0 || root == 127 ? 1 : 2, results.size());
      for (var f : results) {
        assertTrue(f.isBitSet(root));
        boolean lower = root > 0 && f.isBitSet(root - 1);
        assertTrue(lower || root < 127 && f.isBitSet(root + 1));
        int selected = 0;
        for (int k = 0; k < 128; k++) if (f.isBitSet(k)) selected++;
        assertEquals(2, selected);
        assertEquals(lower && PIN ? 1 : 2, f.getBitsSet());
        assertEquals(lower ? (PIN ? root : root + 1) : root + 2, f.getSizeAfterLastBitSet());
        pairs++;
      }
    }
    assertEquals(254, pairs);
  }

  private static String numericRecord(BitArray128 f, int length) {
    return f.getIndex() + " " + f.hashCode() + " " + f.getL1() + " " + f.getL2() + " " + length;
  }

  @Test
  void decimalInput() throws Exception {
    for (int length = 0; length <= 128; length++) {
      var source = bits(length);
      var stream = stream(numericRecord(source, length) + " next");
      var copy = BitArray128.read(stream);
      assertEquals(length, copy.getSizeAfterLastBitSet());
      assertEquals(source, copy);
      assertEquals(source.getIndex(), copy.getIndex());
      assertEquals(source.hashCode(), copy.hashCode());
      assertEquals('n', stream.read());
    }
    var s = stream(Long.MIN_VALUE + " " + Long.MAX_VALUE);
    assertEquals(Long.MIN_VALUE, BitArray128.parseLong(s));
    assertEquals(Long.MAX_VALUE, BitArray128.parseLong(s));
    assertThrowsExactly(NumberFormatException.class, () -> BitArray128.parseLong(stream("x ")));
  }

  @Test
  void outputLength() throws Exception {
    for (int length = 0; length <= 128; length++) {
      var f = bits(length);
      String record = f.write2String();
      if (PIN) {
        assertEquals((char) length, record.charAt(record.length() - 1));
        if (length >= 48 && length <= 57)
          assertEquals(length - 48, BitArray128.read(stream(record)).getSizeAfterLastBitSet());
        else
          assertThrowsExactly(NumberFormatException.class, () -> BitArray128.read(stream(record)));
      } else {
        assertEquals(numericRecord(f, length), record);
        var copy = BitArray128.read(stream(record));
        assertEquals(f, copy);
        assertEquals(length, copy.getSizeAfterLastBitSet());
        assertEquals(f.getBitsSet(), copy.getBitsSet());
      }
    }
    var f = new FragmentDefinedByBondsIdCode(bits(128));
    f.setIdCode("sample");
    f.setFrequency(7);
    var record = f.write2String();
    if (PIN)
      assertThrowsExactly(
          NumberFormatException.class, () -> FragmentDefinedByBondsIdCode.read(stream(record)));
    else {
      var copy = FragmentDefinedByBondsIdCode.read(stream(record));
      assertEquals(7, copy.getFrequency());
      assertEquals("sample", copy.getIdCode());
      assertEquals(2, copy.getBitsSet());
      assertEquals(128, copy.getBitArray().getSizeAfterLastBitSet());
    }
  }

  @Test
  void recordState() throws Exception {
    var empty = new FragmentDefinedByBondsIdCode();
    assertEquals(0, empty.getBitsSet());
    assertEquals("", empty.getIdCode());
    var id = new SmilesParser().parseMolecule("CCO").getIDCode();
    var b = bits(1);
    var r = FragmentDefinedByBondsIdCode.read(stream(id + "\t3 " + numericRecord(b, 1)));
    assertEquals(id, r.getIdCode());
    assertEquals(3, r.getFrequency());
    assertEquals(1, r.getBitsSet());
    assertTrue(r.compareTo(empty) > 0);
    var copy = new FragmentDefinedByBondsIdCode(r);
    copy.incrementFrequency();
    assertEquals(0, copy.compareTo(r));
    assertEquals(4, copy.getFrequency());
    assertEquals(3, r.getFrequency());
    assertSame(copy.getBitArray(), r.getBitArray());
    var high = new BitArray128();
    high.setBit(127);
    assertFalse(copy.isOverlappingBits(high));
    copy.addBits(high);
    assertTrue(copy.isOverlappingBits(high));
    assertEquals(2, r.getBitsSet());
    assertEquals("", FragmentDefinedByBondsIdCode.parseString(stream("\t")));
  }

  private static class Guarded extends ByteArrayInputStream {
    int eof;

    Guarded(String text) {
      super(text.getBytes(StandardCharsets.US_ASCII));
    }

    @Override
    public synchronized int read() {
      int ch = super.read();
      if (ch == -1 && ++eof > 1) throw new IllegalStateException("second EOF");
      return ch;
    }
  }

  @Test
  void missingDelimiter() {
    for (var text : List.of("", "sample", "sample 4"))
      for (boolean whole : List.of(true, false)) {
        var s = new Guarded(text);
        org.junit.jupiter.api.function.Executable read =
            () -> {
              if (whole) FragmentDefinedByBondsIdCode.read(s);
              else FragmentDefinedByBondsIdCode.parseString(s);
            };
        if (PIN)
          assertEquals(
              "second EOF", assertThrowsExactly(IllegalStateException.class, read).getMessage());
        else assertThrowsExactly(EOFException.class, read);
        assertEquals(PIN ? 2 : 1, s.eof);
      }
  }
}
