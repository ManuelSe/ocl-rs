import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.TorsionDB;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class NaturalInverseTest {
  // COD rows 4759, 4837 and 4819. Columns are peak, weight, lower and upper.
  private static final int[][][] ROWS = {
    {{289, 100, 277, 307}},
    {{186, 42, 176, 196}, {293, 58, 283, 309}},
    // Peaks at 281 and 283 have weights 10 and 7. Merge at their rounded mean.
    {
      {62, 12, 50, 76},
      {182, 30, 169, 201},
      {(281 * 10 + 283 * 7 + 8) / 17, 17, 270, 287},
      {300, 42, 287, 311}
    }
  };

  private void examine(int group, String x, String z, String id, boolean mirror) throws Exception {
    TorsionDB.initialize(TorsionDB.MODE_ANGLES);
    TorsionDB.initialize(TorsionDB.MODE_BINS);
    var rows = ROWS[group];
    var parser = new SmilesParser();
    parser.setRandomSeed(91);
    for (boolean reverse : new boolean[] {false, true}) {
      String tag = mirror == reverse ? "@" : "@@";
      String text = reverse ? z + "[C" + tag + "H](C)C" + x : x + "C[C" + tag + "H](C)" + z;
      var m = parser.parseMolecule(text);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      var gen = new ConformerGenerator(1, null, false);
      assertTrue(gen.initializeConformers(m, ConformerGenerator.STRATEGY_PURE_RANDOM, 400, false));
      assertEquals(1, gen.getRotatableBonds().length);
      var r = gen.getRotatableBonds()[0];
      assertEquals(id + (mirror ? "<" : ">"), r.getTorsionID());
      assertArrayEquals(
          reverse ? new int[] {0, 1, 3, 4} : new int[] {4, 2, 1, 0}, r.getTorsionAtoms());
      assertEquals(rows.length, r.getDefaultTorsions().length);
      assertEquals(rows.length, r.getDefaultFrequencies().length);
      assertEquals(rows.length, r.getDefaultTorsionRanges().length);
      for (int k = 0; k < rows.length; k++) {
        int[] site = rows[mirror ? rows.length - 1 - k : k];
        assertEquals(mirror ? 360 - site[0] : site[0], r.getDefaultTorsions()[k]);
        assertEquals(site[1], r.getDefaultFrequencies()[k]);
        assertEquals(mirror ? 360 - site[3] : site[2], r.getDefaultTorsionRanges()[k][0]);
        assertEquals(mirror ? 360 - site[2] : site[3], r.getDefaultTorsionRanges()[k][1]);
      }
    }
  }

  @Test
  void storedOrientations() throws Exception {
    examine(0, "O", "F", "gJQHBIAIfjdPztTyoLD", false);
    examine(1, "I", "O", "gJQHLJqIZjb`ztTeoBD", false);
    examine(2, "S", "O", "gJQHL@aIZjb`ztTeoBD", false);
  }

  @Test
  void missingOrientations() throws Exception {
    examine(0, "O", "F", "gJQHBIAIfjdPztTyoLD", true);
    examine(1, "I", "O", "gJQHLJqIZjb`ztTeoBD", true);
    examine(2, "S", "O", "gJQHL@aIZjb`ztTeoBD", true);
  }
}
