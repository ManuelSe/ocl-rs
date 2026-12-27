import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;

class SearchSpecTest {
  private static final boolean PIN = true;
  private static final String C = new SmilesParser().parseMolecule("C").getIDCode();
  private static final String CO = new SmilesParser().parseMolecule("CO").getIDCode();
  private static final String[] RXN = {C + "!" + CO};
  private static final byte[][] QUERY = {C.getBytes(StandardCharsets.US_ASCII)};

  private static StructureSearchSpecification structure(float cutoff) {
    return new StructureSearchSpecification(
        StructureSearchSpecification.TYPE_SIMILARITY, QUERY, null, "FragFp", cutoff);
  }

  private static ReactionSearchSpecification reaction(float center, float edge) {
    return new ReactionSearchSpecification(
        ReactionSearchSpecification.TYPE_SIMILARITY, RXN, null, null, null, center, edge);
  }

  @Test
  void nanCutoffs() {
    for (int bits : new int[] {0x7fc00000, 0xffc12345, 0x7f800001}) {
      float nan = Float.intBitsToFloat(bits);
      assertEquals(PIN, structure(nan).validate() == null);
      assertEquals(PIN, reaction(nan, 0f).validate() == null);
      assertEquals(PIN, reaction(0.5f, nan).validate() == null);
    }
  }

  @Test
  void thresholdEdges() {
    for (float value :
        new float[] {
          Float.NEGATIVE_INFINITY,
          -Float.MIN_VALUE,
          -0f,
          0f,
          Float.MIN_VALUE,
          Math.nextDown(0.5f),
          0.5f,
          Math.nextUp(0.5f),
          Math.nextDown(1f),
          1f,
          Math.nextUp(1f),
          Float.POSITIVE_INFINITY
        }) {
      assertEquals(value >= 0.5f && value <= 1, structure(value).validate() == null);
      assertEquals(value >= 0.5f && value <= 1, reaction(value, 0f).validate() == null);
      assertEquals(value >= 0f && value <= 1, reaction(0.5f, value).validate() == null);
      assertEquals(value, structure(value).getSimilarityThreshold());
      assertEquals(value, reaction(value, 1f).getReactionCenterSimilarity());
      assertEquals(value, reaction(1f, value).getPeripherySimilarity());
    }
    assertNotNull(
        new StructureSearchSpecification(2, QUERY, null, "UnknownDescriptor", 1).validate());
    assertEquals("FragFp", structure(1).getDescriptorShortName());
  }

  @Test
  void externalCriteria() {
    for (boolean useNull : new boolean[] {false, true}) {
      var ss =
          new StructureSearchSpecification(
              StructureSearchSpecification.TYPE_NO_STRUCTURE,
              useNull ? null : new byte[0][],
              null,
              null,
              0);
      var rs =
          new ReactionSearchSpecification(
              ReactionSearchSpecification.TYPE_NO_REACTION,
              useNull ? null : new String[0],
              null,
              null,
              null);
      assertEquals(0, ss.getStructureCount());
      assertEquals(0, rs.getReactionCount());
      assertEquals(!PIN, ss.validate() == null);
      assertEquals(!PIN, rs.validate() == null);
    }
  }

  @Test
  void missingChemicalQuery() {
    for (int type = 1; type <= 7; type++) {
      assertNotNull(new StructureSearchSpecification(type, null, null, null, 1).validate());
      if (type <= 5) {
        assertNotNull(new ReactionSearchSpecification(type, null, null, null, null).validate());
        for (String empty : new String[] {null, ""})
          assertNotNull(
              new ReactionSearchSpecification(type, new String[] {RXN[0], empty}, null, null, null)
                  .validate());
      }
    }
  }

  @Test
  void suppliedRetron() {
    long[][] words = {{1, 2, 3, 4, 5, 6, 7, 8}, null, {8, 7, 6, 5, 4, 3, 2, 1}};
    var spec = new ReactionSearchSpecification(new String[] {C, CO, C}, words);
    assertTrue(spec.isRetronSearch());
    for (int i = 0; i < 3; i++) {
      assertNull(spec.getReactionDescriptor(i));
      assertSame(PIN ? null : words[i], spec.getRetronDescriptor(i));
    }
    spec.removeDescriptors();
    assertNull(spec.getRetronDescriptor(0));
    var full = new ReactionSearchSpecification(2, RXN, words, null, null, 1f, 0f);
    assertSame(PIN ? words[0] : null, full.getRetronDescriptor(0));
  }

  @Test
  void descriptorRoles() {
    long[][] rx = {{10L}}, before = {{20L}}, after = {{30L}};
    var data = new ReactionSearchSpecification(1, RXN, rx, before, after);
    assertEquals(1, data.getReactionCount());
    assertEquals(RXN[0], data.getEncodedQuery(0));
    assertSame(rx[0], data.getReactionDescriptor(0));
    assertSame(before[0], data.getReactantDescriptor(0));
    assertSame(after[0], data.getProductDescriptor(0));
    assertTrue(data.toString().contains("reactantDescriptorCount:1"));
    data.removeDescriptors();
    assertNull(data.getReactantDescriptor(0));
    assertNull(data.getProductDescriptor(0));
    assertNull(data.getReactionDescriptor(0));
    assertEquals(RXN[0], data.getEncodedQuery(0));
    assertNull(new ReactionSearchSpecification(new String[] {C}, null).getRetronDescriptor(0));
    var ss = new StructureSearchSpecification(2, QUERY, rx, "FragFp", 0.75f);
    assertSame(rx[0], ss.getDescriptor(0));
    ss.removeDescriptors();
    assertNull(ss.getDescriptor(0));
    assertArrayEquals(QUERY[0], ss.getIDCode(0));
    assertTrue(ss.toString().contains("FragFp"));
  }

  @Test
  void typeAndFlagIndependence() {
    for (int type = 0; type < 8; type++) {
      var s = new StructureSearchSpecification(type, QUERY, null, "FragFp", 1);
      for (int mask : new int[] {0, 1, 3, 2, 3, 0}) {
        s.setSingleMatchOnly((mask & 2) != 0);
        s.setLargestFragmentOnly((mask & 1) != 0);
        assertEquals((mask & 1) != 0, s.isLargestFragmentOnly());
        assertEquals((mask & 2) != 0, s.isSingleMatchOnly());
        boolean[] flags = {
          s.isNoStructureSearch(),
          s.isSubstructureSearch(),
          s.isSimilaritySearch(),
          s.isExactSearch(),
          s.isNoStereoSearch(),
          s.isTautomerSearch(),
          s.isNoStereoTautomerSearch(),
          s.isBackboneSearch()
        };
        for (int i = 0; i < flags.length; i++) assertEquals(i == type, flags[i]);
      }
      var r = new ReactionSearchSpecification(type, RXN, null, null, null);
      boolean[] flags = {
        r.isNoReactionSearch(),
        r.isSubreactionSearch(),
        r.isSimilaritySearch(),
        r.isRetronSearch(),
        r.isExactSearch(),
        r.isNoStereoSearch()
      };
      for (int i = 0; i < flags.length; i++) assertEquals(i == type, flags[i]);
    }
  }
}
