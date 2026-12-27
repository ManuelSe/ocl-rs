import static com.actelion.research.chem.reaction.FunctionalGroupClassifier.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFunctionalGroups;
import com.actelion.research.chem.reaction.ClassificationData;
import com.actelion.research.chem.reaction.FunctionalGroupClassifier;
import java.util.*;
import org.junit.jupiter.api.Test;

class FunctionalHierarchyTest {
  private static final boolean PIN = true;
  private static final DescriptorHandlerFunctionalGroups HANDLER = new DescriptorHandlerFunctionalGroups();

  private static StereoMolecule alcohols(int n) {
    var m = new StereoMolecule();
    for (int i = 0; i < n; i++) m.addBond(m.addAtom(6), m.addAtom(8), Molecule.cBondTypeSingle);
    return m;
  }

  @Test
  void manyOccurrences() {
    for (int n : new int[] {128, 129, 255, 256, 257}) {
      var m = alcohols(n);
      var f = new FunctionalGroupClassifier(m);
      assertEquals(Map.of(0x357, n), f.getFunctionGroupCountMap());
      int[][] desc = f.getOrganicFunctionalGroupCounts();
      assertEquals(PIN ? (byte) n : n, desc[0][1]);
      assertArrayEquals(desc, HANDLER.createDescriptor(m));
      assertEquals(PIN && n == 256, HANDLER.calculationFailed(desc));
      if (!PIN) {
        assertArrayEquals(desc, HANDLER.decode(HANDLER.encode(desc)));
        assertEquals(1f, HANDLER.getSimilarity(desc, desc));
      }
    }
  }

  @Test
  void smallCounts() {
    for (int n : new int[] {1, 2, 3, 16, 64, 127}) {
      int[][] desc = HANDLER.createDescriptor(alcohols(n));
      assertArrayEquals(new int[][] {{0x357, n}}, desc);
      assertArrayEquals(desc, HANDLER.decode(HANDLER.encode(desc)));
      assertEquals(1f, HANDLER.getSimilarity(desc, desc));
    }
  }

  @Test
  void dictionaryAndScores() {
    var d = ClassificationData.getInstance();
    assertEquals(PIN ? "R2C(-X)-C(=O)-Ar" : "CH3-OH", d.getEFGName(0x357, 8));
    assertEquals(PIN ? "N-Met  Met<>Si" : "B at N", d.getEFGName(0xbe, 8));
    assertEquals(PIN ? -1 : 1, getFunctionalGroupEquivalenceLevel(0x356, 0x357));
    if (!PIN) {
      assertEquals("C-CH2-OH", d.getEFGName(0x356, 8));
      assertEquals("R-CH2-OH", d.getEFGName(0x357, 7));
      assertEquals("N-Met  Met<>Si", d.getEFGName(0xbf, 7));
      assertNull(d.getEFGName(0x4e, 7));
      assertEquals(2, getFunctionalGroupEquivalenceLevel(0x4e, 0x4f));
      assertEquals(3, getFunctionalGroupEquivalenceLevel(0x350, 0x357));
      assertEquals(-1, getFunctionalGroupEquivalenceLevel(0, 0x357));
      int[][] a = {{850, 1}, {852, 1}, {853, 1}};
      int[][] b = {{848, 1}, {850, 1}, {854, 1}};
      // One exact match and two disjoint matches two and three levels up.
      double raw = 2.5 / 3.5;
      double normalized = 1 - Math.pow(1 - Math.pow(raw, 0.7), 1 / 0.7);
      assertEquals(normalized, HANDLER.getSimilarity(a, b), 2e-7);
      assertEquals(HANDLER.getSimilarity(a, b), HANDLER.getSimilarity(b, a));
      assertArrayEquals(new int[] {850, 1}, a[0]);
    }
  }

  @Test
  void fragments() {
    var p = new SmilesParser();
    for (String s : new String[] {"CO", "OC", "[13CH3]O"}) {
      var f = new FunctionalGroupClassifier(p.parseMolecule(s));
      assertArrayEquals(new int[][] {{0x357, 1}}, f.getOrganicFunctionalGroupCounts());
      assertEquals(Map.of(0x357, 1), f.getFunctionGroupCountMap());
    }
    for (String s : new String[] {"CCO", "OCC", "CCCO"})
      assertArrayEquals(new int[][] {{0x356, 1}}, HANDLER.createDescriptor(p.parseMolecule(s)));
    assertArrayEquals(new int[][] {{0x355, 1}}, HANDLER.createDescriptor(p.parseMolecule("CC(O)C")));
    assertArrayEquals(new int[][] {{0x356, 1}, {0x357, 1}},
        HANDLER.createDescriptor(p.parseMolecule("CO.OCC")));
    assertEquals(0, HANDLER.createDescriptor(p.parseMolecule("CCC")).length);
    assertEquals(1f, HANDLER.getSimilarity(new int[0][], new int[0][]));
    assertTrue(Float.isNaN(HANDLER.getSimilarity(null, new int[0][])));
    assertNotSame(HANDLER, HANDLER.getThreadSafeCopy());
    assertSame(DescriptorHandlerFunctionalGroups.getDefaultInstance(),
        DescriptorHandlerFunctionalGroups.getDefaultInstance());
    assertEquals(HANDLER.getInfo().version, HANDLER.getVersion());
  }

  @Test
  void hierarchyBoundaries() {
    var d = ClassificationData.getInstance();
    assertSame(d, ClassificationData.getInstance());
    for (int i = 0; i < 1024; i++) {
      assertEquals(0, getFunctionalGroupEquivalenceLevel(i, i));
      for (int level = 0; level <= 8; level++) {
        int suffix = (1 << (8 - level)) - 1;
        assertEquals(d.getEFGName(i & ~suffix, level), d.getEFGName(i | suffix, level));
      }
      for (int j = 0; j < i; j++) {
        int l = getFunctionalGroupEquivalenceLevel(i, j);
        assertEquals(l, getFunctionalGroupEquivalenceLevel(j, i));
        assertTrue(l == -1 || l >= 1 && l <= 7 && i >> l == j >> l);
      }
    }
  }

  @Test
  void reactionTables() {
    var d = ClassificationData.getInstance();
    assertArrayEquals(new int[] {53, 27, 13, 14, 221}, new int[] {d.getHEntries(), d.getDEntries(),
        d.getEEntries(), d.getCEntries(), d.getREntries()});
    for (int i = 0; i < d.getHEntries(); i++) {
      assertFalse(d.getHConstructionName(i).isBlank());
      assertFalse(d.getHFragmentationName(i).isBlank());
      assertTrue(d.getHRxnGroupDef(i) >= 0);
      if (i != 0) assertTrue(d.getHRxnDelta(i) <= d.getHRxnDelta(i - 1));
    }
    for (int i = 0; i < d.getDEntries(); i++) {
      assertFalse(d.getDConstructionName(i).isBlank());
      assertFalse(d.getDFragmentationName(i).isBlank());
      if (i != 0) assertTrue(d.getDRxnDelta(i) <= d.getDRxnDelta(i - 1));
    }
    for (int i = 0; i < d.getEEntries(); i++) {
      assertFalse(d.getERearrangementName(i).isBlank());
      if (i != 0) assertTrue(d.getERxnDelta(i) <= d.getERxnDelta(i - 1));
    }
    for (int i = 0; i < d.getCEntries(); i++) {
      assertFalse(d.getCRingClosureName(i).isBlank());
      assertFalse(d.getCRingOpeningName(i).isBlank());
      if (i != 0) assertTrue(d.getCRxnDelta(i) >= d.getCRxnDelta(i - 1));
    }
    assertEquals("RE''", d.getRRefuncName(0));
    assertTrue(d.getRRxnSymmetric(0));
    assertFalse(d.getRRxnSymmetric(1));
    assertEquals(6, d.getRRxnDef(0, 0, 0));
    assertEquals(1, d.getRRxnDef(0, 0, 1));
    assertEquals(1, d.getRRxnDef(0, 1, 0));
    assertEquals(6, d.getRRxnDef(0, 1, 1));
    for (int i = 0; i < d.getREntries(); i++) {
      assertFalse(d.getRRefuncName(i).isBlank());
      if (i != 0) assertTrue(d.getRRxnDelta(i) <= d.getRRxnDelta(i - 1));
      assertTrue(d.getRRxnMasks(i) >= 1);
      assertTrue(d.getRRxnFGroups(i) <= 4);
      for (int j = 0; j < d.getRRxnMasks(i); j++)
        for (int k = 0; k < 4; k++) assertTrue(d.getRRxnDef(i, j, k) < 128);
    }
  }

  // Scores in tenths. Enumerate each partial injection from left to right.
  private static int best(int[] left, int[] right, int i, int used) {
    if (i == left.length) return 0;
    int optimum = best(left, right, i + 1, used);
    for (int j = 0; j < right.length; j++) {
      if ((used & (1 << j)) != 0) continue;
      int level = getFunctionalGroupEquivalenceLevel(left[i], right[j]);
      if (level >= 0)
        optimum = Math.max(optimum, 10 - level + best(left, right, i + 1, used | (1 << j)));
    }
    return optimum;
  }

  private static int[][] pairs(int[] ids) {
    return Arrays.stream(ids).mapToObj(id -> new int[] {id, 1}).toArray(int[][]::new);
  }

  @Test
  void exhaustiveScores() {
    int comparisons = 0;
    for (int[] alphabet : new int[][] {
        {848, 850, 851, 852, 853, 854, 855, 856},
        {0, 1, 2, 3, 4, 5, 6, 7},
        {190, 191, 237, 238, 292, 293, 325, 855}}) {
      var inputs = new ArrayList<int[]>();
      for (int mask = 1; mask < 256; mask++) {
        int n = Integer.bitCount(mask);
        if (n > 4) continue;
        int[] ids = new int[n];
        int k = 0;
        for (int i = 0; i < 8; i++)
          if ((mask & (1 << i)) != 0) ids[k++] = alphabet[i];
        inputs.add(ids);
      }
      for (int i = 0; i < inputs.size(); i++)
        for (int j = i; j < inputs.size(); j++) {
          int[] a = inputs.get(i);
          int[] b = inputs.get(j);
          double weight = best(a, b, 0, 0) / 10.0;
          double raw = weight / (a.length + b.length - weight);
          double expected = 1 - Math.pow(1 - Math.pow(raw, 0.7), 1 / 0.7);
          int[][] x = pairs(a);
          int[][] y = pairs(b);
          float actual = HANDLER.getSimilarity(x, y);
          assertEquals(expected, actual, 2e-6);
          assertEquals(actual, HANDLER.getSimilarity(y, x));
          comparisons++;
        }
    }
    assertEquals(39609, comparisons);
  }
}
