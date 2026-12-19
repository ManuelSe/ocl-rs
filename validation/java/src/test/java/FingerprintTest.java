import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.prediction.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class FingerprintTest {
  @Test
  void signedWordLayoutAndSimilarity() {
    var handler = new DescriptorHandlerLongFFP512();
    assertEquals("1.2.1", handler.getVersion());
    long[] a = {Long.MIN_VALUE, 1, 0, 0, 0, 0, 0, 1};
    long[] b = {Long.MIN_VALUE, 2, 0, 0, 0, 0, 0, 1};
    String hex = "8000000000000000" + "0000000000000001" + "0".repeat(95) + "1";
    assertArrayEquals(a, handler.decode(hex));
    assertArrayEquals(a, handler.decode(hex.getBytes(StandardCharsets.US_ASCII)));
    assertArrayEquals(a, handler.decode(handler.encode(a)));
    assertEquals(0.5f, handler.getSimilarity(a, b));
    assertEquals(0.5f, handler.getSimilarity(b, a));
    assertEquals(1f, handler.getSimilarity(a, a));
    assertEquals(0f, handler.getSimilarity(a, new long[8]));
    assertTrue(Float.isNaN(handler.getSimilarity(new long[8], new long[8])));
    assertTrue(handler.calculationFailed(handler.createDescriptor(null)));
    assertTrue(handler.calculationFailed(handler.decode((String) null)));
    assertEquals(0f, handler.getSimilarity(a, new long[0]));
  }

  @Test
  void keyOrderAndTraversal() {
    var handler = DescriptorHandlerLongFFP512.getDefaultInstance();
    var mol = Runner.parse("CCOc1ccccc1");
    var words = handler.createDescriptor(mol);
    assertEquals(8, words.length);
    assertArrayEquals(
        words, handler.getThreadSafeCopy().createDescriptor(Runner.parse("c1ccccc1OCC")));
    assertFalse(Arrays.equals(words, handler.createDescriptor(Runner.parse("CC"))));
    var bits = new BitSet();
    for (int i = 0; i < SSSearcherWithIndex.getNoOfKeys(); i++) {
      var search = new SSSearcher();
      search.setMol(SSSearcherWithIndex.getKeyFragment(i), mol);
      bits.set(i, search.isFragmentInMolecule(SSSearcher.cIndexMatchMode));
    }
    assertFalse(bits.isEmpty());
    for (int i = 0; i < 512; i++)
      assertEquals(bits.get(i), (words[i / 64] & (Long.MIN_VALUE >>> (i % 64))) != 0, "key " + i);
  }

  @Test
  void modelContributionsAndOrder() {
    var predictor = new CLogPPredictor();
    var sol = new SolubilityPredictor();
    for (String[] order : new String[][] {{"CCO", "OCC"}, {"CCCO", "OCCC"}, {"CCCCO", "OCCCC"}}) {
      var m = Runner.parse(order[0]);
      var reverse = Runner.parse(order[1]);
      var increments = new float[m.getAtoms()];
      Arrays.fill(increments, Float.NaN);
      predictor.getCLogPIncrements(m, increments);
      float sum = 0;
      for (float x : increments) {
        assertTrue(Float.isFinite(x));
        sum += x;
      }
      assertEquals(sum, predictor.assessCLogP(m));
      assertEquals(sum, predictor.assessCLogP(reverse), 1e-5);
      float logS = sol.assessSolubility(m);
      assertTrue(Float.isFinite(logS) && logS != SolubilityPredictor.cSolubilityUnknown);
      assertEquals(logS, sol.assessSolubility(reverse), 1e-5);
    }
    float[] missing = {Float.NaN};
    predictor.getCLogPIncrements(Runner.parse("[Xe]"), missing);
    assertTrue(Float.isNaN(missing[0]));
  }
}
