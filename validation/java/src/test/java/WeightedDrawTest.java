import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.BaseConformer;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class WeightedDrawTest {
  private static final String CARBON = "gC`@Dij@zHXis]HNB";
  private static final String CHLORINE = "gC`HADIKTAuhis^XH";

  static BaseConformer base(String name) throws Exception {
    var g = new ConformerGenerator(17, null, false);
    assertTrue(g.initializeConformers(new SmilesParser().parseMolecule(name),
        ConformerGenerator.STRATEGY_LIKELY_RANDOM, 400, false));
    assertEquals(2, g.getRotatableBondCount());
    assertEquals(9, g.getPotentialConformerCount());
    assertNotNull(g.getNextConformer());
    assertEquals(1, g.getBaseConformerMap().size());
    return g.getBaseConformerMap().firstEntry().getValue();
  }

  @Test
  void resourceRows() throws Exception {
    for (String name : List.of("CCCCC", "C(CCC)C", "CCCCCl", "ClCCCC")) {
      var b = base(name);
      assertArrayEquals(new int[] {1, 1}, b.getMostLikelyTorsionIndexes());
      for (int i = 0; i < 2; i++) {
        boolean chlorine = name.contains("Cl") && i == 1;
        var r = b.getRotatableBonds()[i];
        assertEquals(chlorine ? CHLORINE : CARBON, r.getTorsionID());
        short[] angles = chlorine ? new short[] {65,180,295} : new short[] {68,180,292};
        short[] weights = chlorine ? new short[] {45,55,45} : new short[] {9,91,9};
        assertArrayEquals(angles, r.getDefaultTorsions());
        assertArrayEquals(weights, r.getDefaultFrequencies());
        for (int j = 0; j < 3; j++) {
          assertEquals(angles[j], b.getTorsion(i,j));
          assertEquals(weights[j] / (chlorine ? 145.0 : 109.0), b.getTorsionLikelyhood(i,j), 1e-15);
        }
      }
    }
  }

  @Test
  void interpolation() throws Exception {
    var b = base("CCCCCl");
    for (int i = 0; i < 2; i++) {
      int wing = i == 0 ? 9 : 45;
      int total = i == 0 ? 109 : 145;
      for (int step = 0; step <= 64; step++) {
        // Exact counts at the midpoints of a common-denominator grid.
        int bins = 64 * 3 * total;
        int side = (64 - step) * 3 * wing + step * total;
        int[] actual = new int[3];
        for (int j = 0; j < bins; j++) {
          int pick = b.getLikelyRandomTorsionIndex(i, (j + .5) / bins, step / 64.0);
          actual[pick]++;
        }
        assertArrayEquals(new int[] {side, bins - 2 * side, side}, actual, "step " + step);
      }
    }
  }

  @Test
  void endpointPolicy() throws Exception {
    var b = base("C(CCC)C");
    double first = 9.0 / 109;
    assertEquals(0, b.getLikelyRandomTorsionIndex(1, 0, 0));
    assertEquals(0, b.getLikelyRandomTorsionIndex(1, first, 0));
    assertEquals(1, b.getLikelyRandomTorsionIndex(1, Math.nextUp(first), 0));
    assertEquals(2, b.getLikelyRandomTorsionIndex(1, Math.nextDown(1.0), 0));
    assertEquals(0, b.getLikelyRandomTorsionIndex(1, 1.0 / 3, 1));
    assertEquals(1, b.getLikelyRandomTorsionIndex(1, 2.0 / 3, 1));
    assertEquals(2, b.getLikelyRandomTorsionIndex(1, 1, 1));
  }
}
