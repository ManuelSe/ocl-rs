import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class UniformReturnTest {
  // Three single-conformation fragments, two independently drawn three-way indices.
  static int returns(long seed, int limit) {
    var rng = new Random(seed);
    boolean[] seen = new boolean[9];
    for (int n = 0; n < 9; n++) {
      boolean added = false;
      for (int i = 0; i < limit; i++) {
        for (int j = 0; j < 3; j++) rng.nextInt(1);
        int state = 3 * rng.nextInt(3) + rng.nextInt(3);
        if (seen[state]) continue;
        seen[state] = true;
        added = true;
        break;
      }
      if (!added) return n;
    }
    return 9;
  }

  static int observed(long seed) throws Exception {
    var g = new ConformerGenerator(seed, null, false);
    assertTrue(g.initializeConformers(new SmilesParser().parseMolecule("CCCCC"),
        ConformerGenerator.STRATEGY_PURE_RANDOM, 400, false));
    int n = 0;
    while (g.getNextConformer() != null) assertTrue(++n <= 9);
    assertEquals(n, g.getConformerCount());
    assertEquals(9, g.getPotentialConformerCount());
    assertEquals(n, g.getTorsionSetStrategy().getTorsionSetCount());
    assertEquals(0, g.getTorsionSetStrategy().getFailureCount());
    return n;
  }

  @Test
  void lastChance() throws Exception {
    assertEquals(8, returns(24061, 63));
    assertEquals(9, returns(24061, 64));
    assertEquals(9, observed(24061));
  }

  @Test
  void noExtraDraw() throws Exception {
    assertEquals(9, returns(22578, 65));
    assertEquals(8, returns(22578, 64));
    assertEquals(8, observed(22578));
  }
}
