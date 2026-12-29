import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.reaction.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // The command-line probes temporarily own System.in and System.out.
class DescriptorWordTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(7);
    var m = p.parseMolecule(s);
    assertNotNull(m);
    return m;
  }

  private static int count(long[] a, int from, int to) {
    int n = 0;
    for (int i = from; i < to; i++) n += Long.bitCount(a[i]);
    return n;
  }

  private static void packed(int[] words, long[] wide) {
    assertEquals(words.length, wide.length * 2);
    for (int i = 0; i < wide.length; i++)
      assertEquals(((long) words[2 * i] << 32) | Integer.toUnsignedLong(words[2 * i + 1]), wide[i]);
  }

  @Test
  void weightedReaction() {
    var f = new DescriptorHandlerReactionFP();
    assertSame(f, f.getThreadSafeCopy());
    assertEquals("RxnFP", f.getInfo().shortName);
    assertEquals("1.0.0", f.getVersion());
    long[] a = new long[16], b = new long[16];
    a[0] = Long.MIN_VALUE | 1;
    b[0] = Long.MIN_VALUE;
    a[7] = b[7] = 1;
    b[7] |= Long.MIN_VALUE;
    a[8] = b[8] = 1;
    a[15] = 3;
    b[15] = 12;
    // Center intersection 2, union 4. Periphery intersection 1, union 5.
    float expected = .8f * .5f + (1f - .8f) * .2f;
    assertEquals(.5f, DescriptorHandlerReactionFP.getSimilarityTanimoto(a, b, 0, 8));
    assertEquals(.2f, DescriptorHandlerReactionFP.getSimilarityTanimoto(a, b, 8, 16));
    assertEquals(1f, DescriptorHandlerReactionFP.getSimilarityTanimoto(a, b, 1, 7));
    assertEquals(1f, DescriptorHandlerReactionFP.getSimilarityTanimoto(a, b, 8, 8));
    for (boolean flip : List.of(false, true)) {
      long[] x = flip ? a : b, y = flip ? b : a;
      assertEquals(.5f, f.getReactionCenterSimilarity(x, y));
      assertEquals(.2f, f.getPeripherySimilarity(x, y));
      assertEquals(expected, f.getSimilarity(x, y));
      assertEquals(1f, f.getSimilarity(x, x));
    }
    long[] failed = f.createDescriptor(new Reaction());
    assertTrue(f.calculationFailed(failed));
    assertNull(f.createDescriptor(null));
    for (long[] missing : new long[][] {failed, null}) {
      assertEquals(0f, f.getSimilarity(a, missing));
      assertEquals(0f, f.getReactionCenterSimilarity(missing, b));
      assertEquals(0f, f.getPeripherySimilarity(b, missing));
    }
  }

  private static long[] reaction(String left, String right) {
    var r = new Reaction();
    r.addReactant(mol(left));
    r.addProduct(mol(right));
    return DescriptorHandlerReactionFP.getDefaultInstance().createDescriptor(r);
  }

  @Test
  void reactionRegions() {
    var f = DescriptorHandlerReactionFP.getDefaultInstance();
    String a = "[CH3:1][OH:2]", b = "[CH2:1]=[O:2]";
    var change = reaction(a, b);
    assertEquals(16, change.length);
    assertEquals(0, count(change, 8, 16));
    assertTrue(count(change, 0, 8) > 0);
    assertArrayEquals(change, reaction("[OH:9][CH3:4]", "[O:9]=[CH2:4]"));
    var reverse = reaction(b, a);
    assertEquals(1f, f.getPeripherySimilarity(change, reverse));
    assertTrue(f.getReactionCenterSimilarity(change, reverse) < 1);
    var unchanged = reaction(a, a);
    assertEquals(0, count(unchanged, 0, 8));
    assertTrue(count(unchanged, 8, 16) > 0);
    assertEquals(0, f.getSimilarity(change, unchanged));
    var tail = reaction("[CH3:3][CH2:1][OH:2]", "[CH3:3][CH:1]=[O:2]");
    assertEquals(2, count(tail, 8, 16));
    assertTrue(count(tail, 0, 8) > 0);
    assertArrayEquals(tail, f.decode(f.encode(tail)));
    assertTrue(f.calculationFailed(reaction("CO", "C=O")));
  }

  private static BitSet paths(int size, String... tokens) {
    var bits = new BitSet(size);
    for (String token : tokens) bits.set(new Random(token.hashCode()).nextInt(size));
    return bits;
  }

  private static void pathBits(StereoMolecule m, String... tokens) {
    var gen = new FingerPrintGenerator();
    var expected = paths(512, tokens);
    assertEquals(expected, gen.getFingerprint(m));
    assertEquals(paths(127, tokens), gen.getFingerprint(m, 127));
    int[] words = new int[16];
    byte[] bytes = new byte[64];
    for (int bit = 0; bit < 512; bit++)
      if (expected.get(bit)) {
        words[bit % 16] |= 1 << (bit / 16);
        bytes[bit / 8] |= (byte) (128 >> (bit % 8));
      }
    assertArrayEquals(bytes, FingerPrintGenerator.getBitSetBits(gen.getFingerprint(m)));
    var narrow = DescriptorHandlerPFP512.getDefaultInstance();
    var wide = DescriptorHandlerLongPFP512.getDefaultInstance();
    var actual = narrow.createDescriptor(m);
    var other = wide.createDescriptor(m);
    assertArrayEquals(words, actual);
    packed(words, other);
    assertEquals(narrow.encode(actual), wide.encode(other));
    assertArrayEquals(other, wide.decode(narrow.encode(actual)));
  }

  @Test
  void knownPaths() {
    pathBits(mol("CCO"), "C", "O", "C-C", "C-O", "C-C-O");
    pathBits(mol("OCC"), "C", "O", "C-C", "C-O", "C-C-O");
    pathBits(mol("C=O"), "C", "O", "C=O");
    pathBits(mol("N#C"), "C", "N", "C#N");
    pathBits(mol("CCC(C)C"), "C", "C-C", "C-C-C", "C-C-C-C");
    pathBits(mol("c1ccccc1"), "C", "C:C", "C:C:C", "C:C:C:C", "C:C:C:C:C", "C:C:C:C:C:C");
    pathBits(
        mol("CCCCCCCC"),
        "C",
        "C-C",
        "C-C-C",
        "C-C-C-C",
        "C-C-C-C-C",
        "C-C-C-C-C-C",
        "C-C-C-C-C-C-C");
    pathBits(mol("C.O"), "C", "O");
  }

  private static StereoMolecule aqua(int explicit, boolean reverse, boolean isotope) {
    var m = new StereoMolecule();
    int first = m.addAtom(reverse ? 30 : 8), second = m.addAtom(reverse ? 8 : 30);
    int oxygen = reverse ? second : first;
    m.addBond(first, second, Molecule.cBondTypeMetalLigand);
    for (int n = 0; n < explicit; n++) {
      int h = m.addAtom(1);
      if (isotope) m.setAtomMass(h, 2);
      m.addBond(oxygen, h, Molecule.cBondTypeSingle);
    }
    return m;
  }

  @Test
  void coordinationControls() {
    var basic = aqua(0, false, false);
    // The legacy path encoding reverses characters, including in a two-letter element.
    pathBits(basic, "O", "Zn", "O.Zn", "O.nZ");
    var labelled = aqua(2, false, true);
    var gen = new FingerPrintGenerator();
    assertNotEquals(gen.getFingerprint(basic), gen.getFingerprint(labelled));
    var compact = DescriptorHandlerHashedCFp.getDefaultInstance();
    assertFalse(Arrays.equals(compact.createDescriptor(basic), compact.createDescriptor(labelled)));
    var wide = DescriptorHandlerLongCFP.getDefaultInstance();
    assertArrayEquals(wide.createDescriptor(basic), wide.createDescriptor(aqua(2, false, false)));
    assertFalse(Arrays.equals(wide.createDescriptor(basic), wide.createDescriptor(labelled)));
  }

  @Test
  void explicitWater() {
    var p = new DescriptorHandlerPFP512();
    var q = new DescriptorHandlerLongPFP512();
    var c = new DescriptorHandlerHashedCFp();
    var basic = aqua(0, false, false);
    for (boolean reverse : List.of(true, false))
      for (int n = 1; n <= 2; n++)
        for (int state :
            new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
          var m = aqua(n, reverse, false);
          if (state != 0) m.ensureHelperArrays(state);
          if (PIN) {
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> p.createDescriptor(m));
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> q.createDescriptor(m));
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> c.createDescriptor(m));
          } else {
            pathBits(m, "O", "Zn", "O.Zn", "O.nZ");
            assertArrayEquals(p.createDescriptor(basic), p.createDescriptor(m));
            assertArrayEquals(q.createDescriptor(basic), q.createDescriptor(m));
            assertArrayEquals(c.createDescriptor(basic), c.createDescriptor(m));
          }
          int o = reverse ? 1 : 0;
          assertEquals(2, m.getAtoms());
          assertEquals(2 + n, m.getAllAtoms());
          assertEquals(2 - n, m.getImplicitHydrogens(o));
          assertEquals(1, m.getMetalBondedConnAtoms(o));
          assertEquals(30, m.getAtomicNo(m.getConnAtom(o, n)));
        }
  }

  private static float half(double factor) {
    return (float) (1 - Math.pow(1 - Math.pow(.5, factor), 1 / factor));
  }

  @Test
  void wordSimilarity() {
    int[] a = new int[16], b = new int[16];
    long[] x = new long[8], y = new long[8];
    a[0] = b[0] = Integer.MIN_VALUE;
    a[1] = 3;
    b[1] = 5;
    x[0] = Long.MIN_VALUE | 3;
    y[0] = Long.MIN_VALUE | 5;
    packed(a, x);
    packed(b, y);
    var p = DescriptorHandlerPFP512.getDefaultInstance();
    var q = DescriptorHandlerLongPFP512.getDefaultInstance();
    assertSame(p, p.getThreadSafeCopy());
    assertSame(q, q.getThreadSafeCopy());
    assertEquals("PathFp", p.getInfo().shortName);
    assertSame(p.getInfo(), q.getInfo());
    assertEquals("1.1", p.getVersion());
    assertEquals("1.1", q.getVersion());
    assertEquals(half(.85), p.getSimilarity(a, b));
    assertEquals(half(.85), q.getSimilarity(y, x));
    assertEquals(1f, q.getSimilarity(x, x));
    assertEquals(0f, p.getSimilarity(a, new int[16]));
    assertNull(p.createDescriptor(null));
    assertNull(q.createDescriptor(null));
    var c = DescriptorHandlerHashedCFp.getDefaultInstance();
    var d = DescriptorHandlerLongCFP.getDefaultInstance();
    assertSame(c, c.getThreadSafeCopy());
    assertSame(c.getInfo(), d.getInfo());
    assertEquals("SphereFp", c.getInfo().shortName);
    assertEquals("2.1", c.getVersion());
    assertEquals(half(.6), c.getSimilarity(Arrays.copyOf(a, 32), Arrays.copyOf(b, 32)));
    assertEquals(half(.6), d.getSimilarity(Arrays.copyOf(x, 16), Arrays.copyOf(y, 16)));
    var f = DescriptorHandlerFFP512.getDefaultInstance();
    var g = DescriptorHandlerLongFFP512.getDefaultInstance();
    assertSame(f, f.getThreadSafeCopy());
    assertSame(f.getInfo(), g.getInfo());
    assertEquals("FragFp", f.getInfo().shortName);
    assertEquals(.5f, f.getSimilarity(a, b));
    for (String s : List.of("CCO", "c1ccccc1", "CC(=O)O", "N#C")) {
      var m = mol(s);
      packed(c.createDescriptor(m), d.createDescriptor(m));
      packed(f.createDescriptor(m), g.createDescriptor(m));
    }
  }

  @Test
  void allFragments() {
    var h = DescriptorHandlerAllFragmentsFP.getDefaultInstance();
    assertEquals("AllFragFp", h.getInfo().shortName);
    assertEquals("1.0", h.getVersion());
    DescriptorHandler<long[], StereoMolecule> worker = h.getThreadSafeCopy();
    assertNotSame(worker, h);
    var m = mol("[Na+].[Cl-].[Au]");
    long[] isolated = new long[32];
    isolated[0] = (1L << 11) | (1L << 17);
    isolated[1] = 1L << 15;
    assertArrayEquals(isolated, worker.createDescriptor(m));
    long[] other = isolated.clone();
    other[1] = 1L << 14;
    assertEquals(half(.68), h.getSimilarity(isolated, other));
    var first = worker.createDescriptor(mol("CCO"));
    assertArrayEquals(first, worker.createDescriptor(mol("OCC")));
    assertEquals(3, count(first, 0, 32));
    assertArrayEquals(isolated, worker.createDescriptor(m));
    assertEquals(3, count(first, 0, 32));
  }

  @Test
  void handlers() {
    var full = new DescriptorHandlerStandardFactory();
    var two = new DescriptorHandlerStandard2DFactory();
    ISimilarityHandlerFactory generic = full;
    for (String key : List.of("PathFp", "SphereFp", "RxnFP", "FragFp", "AllFragFp")) {
      var handler = full.getDefaultDescriptorHandler(key);
      assertSame(handler, generic.getDefaultDescriptorHandler(key));
      assertEquals(handler.getClass(), generic.create(key).getClass());
      assertEquals(handler.getClass(), two.create(key).getClass());
      assertNotSame(handler, full.create(key));
    }
    var functional = new DescriptorHandlerFunctionalGroups();
    var counts = functional.createDescriptor(mol("OCCO"));
    assertEquals(1, counts.length);
    assertEquals(2, counts[0][1]);
    String enc = functional.encode(counts);
    assertArrayEquals(counts, functional.decode(enc));
    assertArrayEquals(counts, functional.decode(enc.getBytes(StandardCharsets.US_ASCII)));
  }

  @Test
  void countControls() {
    var h = DescriptorHandlerSkeletonSpheres.getDefaultInstance();
    assertEquals("SkelSpheres", h.getInfo().shortName);
    assertFalse(h.calculationFailed(h.createDescriptor(mol("CC"))));
    assertEquals(half(.7), h.normalizeValue(.5));
    assertEquals(half(.7), h.getSimilarity(new byte[] {1, 1}, new byte[] {1, 3}));
    assertEquals(0f, h.normalizeValue(-.1));
    assertEquals(1f, h.normalizeValue(1.1));
    var ints = new DescriptorHandlerIntVector<int[]>();
    assertEquals("IntVec", ints.getInfo().shortName);
    int[] first = {1, 1};
    assertSame(first, ints.createDescriptor(first));
    assertEquals(half(.42), ints.getSimilarity(first, new int[] {1, 3}));
    assertTrue(Float.isNaN(h.getSimilarity(null, new byte[] {1})));
    assertTrue(Float.isNaN(ints.getSimilarity(first, null)));
  }

  @Test
  void failedCounts() {
    var h = DescriptorHandlerSkeletonSpheres.getDefaultInstance();
    var bytes = h.createDescriptor(mol("CCO"));
    var ints = new DescriptorHandlerIntVector<int[]>();
    var counts = ints.createDescriptor(new int[] {1, 3});
    var missingInts = ints.createDescriptor(new int[0]);
    assertTrue(ints.calculationFailed(missingInts));
    assertTrue(Float.isNaN(ints.getSimilarity(missingInts, counts)));
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> ints.getSimilarity(counts, missingInts));
    else assertTrue(Float.isNaN(ints.getSimilarity(counts, missingInts)));
    var marker = h.encode(null);
    for (var missing :
        List.of(h.decode(marker), h.decode(marker.getBytes(StandardCharsets.US_ASCII)))) {
      assertTrue(h.calculationFailed(missing));
      assertTrue(Float.isNaN(h.getSimilarity(missing, bytes)));
      if (PIN)
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.getSimilarity(bytes, missing));
      else assertTrue(Float.isNaN(h.getSimilarity(bytes, missing)));
    }
  }

  @Test
  void classificationStorage() {
    // Model two independent substitution reports. Unit, permutation and flash rows are writable.
    var first = new Classification();
    var second = new Classification();
    first.mUnitRxns = 1;
    first.mUnitName[0] = "S";
    first.mFlashMol[0][6] = 1;
    first.mFlashAtom[0][6] = 2;
    first.mIndex[0][0][0] = 17;
    first.mIndex[0][1][0] = 23;
    first
            .mIndex[Classification.MAXUNITS - 1][Classification.MAXINDICES - 1][
            Classification.INDEXLEN - 1] =
        29;
    assertEquals(17, first.mIndex[0][0][0]);
    assertEquals(0, first.mIndex[1][0][0]);
    assertEquals(0, second.mIndex[0][0][0]);
    assertEquals(
        0,
        second
            .mIndex[Classification.MAXUNITS - 1][Classification.MAXINDICES - 1][
            Classification.INDEXLEN - 1]);
    assertEquals(0, second.mUnitRxns);
    assertNull(second.mUnitName[0]);
    assertEquals(1, first.mFlashMol[0][6]);
    assertEquals(0, first.mFlashAtom[1][6]);
    assertEquals(0, second.mFlashAtom[0][6]);
  }

  private static class PromptLimit extends Error {}

  private static String runCLI(String text, boolean guard, String... args) {
    var input = System.in;
    var output = System.out;
    var bytes = new ByteArrayOutputStream();
    try (var capture =
        new PrintStream(bytes, true, StandardCharsets.UTF_8) {
          int prompts;

          @Override
          public void print(String s) {
            if ("Molecule:".equals(s) && ++prompts > 4) throw new PromptLimit();
            super.print(s);
          }
        }) {
      System.setIn(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
      System.setOut(capture);
      if (guard) assertThrows(PromptLimit.class, () -> FingerPrintGenerator.main(args));
      else FingerPrintGenerator.main(args);
    } finally {
      System.setIn(input);
      System.setOut(output);
    }
    return bytes.toString(StandardCharsets.UTF_8);
  }

  @Test
  void batchInput() {
    String query = mol("CO").getIDCode();
    String positive = mol("CCO").getIDCode();
    String negative = mol("CC").getIDCode();
    String rows = query + "\n" + positive + "\n" + negative + "\n";
    assertTrue(runCLI(rows, false).strip().endsWith("Total/Not OK 2 1"));
    assertTrue(runCLI(rows + "\n" + positive, false).strip().endsWith("Total/Not OK 2 1"));
  }

  @Test
  void queryEOF() {
    String query = mol("CO").getIDCode();
    String positive = mol("CCO").getIDCode();
    String negative = mol("CC").getIDCode();
    var result = runCLI(positive + "\n\n" + negative + "\n", PIN, query);
    assertTrue(result.contains(positive + "\tOK"));
    assertTrue(result.contains(negative + "\tNOT OK"));
    assertTrue(result.endsWith("Molecule:"));
    assertEquals(PIN ? 4 : 1, runCLI("", PIN, query).split("Molecule:", -1).length - 1);
  }
}
