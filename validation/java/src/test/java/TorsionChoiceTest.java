import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;

class TorsionChoiceTest {
  private static final boolean PIN = true;

  static ConformerGenerator chain(int n) {
    var m = new SmilesParser().parseMolecule("C".repeat(n));
    var g = new ConformerGenerator(123L, RigidFragmentCache.createInstance(null), false);
    assertTrue(g.initializeConformers(m, 1, 40, false));
    assertEquals(n - 3, g.getRotatableBondCount());
    return g;
  }

  static TorsionSet zero(int n) {
    var enc = chain(n).getTorsionSetStrategy().getTorsionSetEncoder();
    return new TorsionSet(new int[n - 3], new int[n - 2], enc);
  }

  @Test
  void equality() throws Exception {
    TorsionSet a = zero(5), b = new TorsionSet(a), wide = zero(37);
    assertTrue(a.equals(b));
    assertEquals(0, a.compareTo(b));
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals("a"));
      assertSame(Object.class, TorsionSet.class.getMethod("hashCode").getDeclaringClass());
      assertTrue(a.equals(wide));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> wide.equals(a));
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals("a"));
      assertEquals(a.hashCode(), b.hashCode());
      assertFalse(a.equals(wide));
      assertFalse(wide.equals(a));
      assertTrue(a.compareTo(wide) < 0);
      assertTrue(wide.compareTo(a) > 0);
      var keys = new HashSet<TorsionSet>();
      assertTrue(keys.add(a));
      assertFalse(keys.add(b));
      assertTrue(keys.add(wide));
      assertEquals(2, new TreeSet<>(keys).size());
    }
  }

  @Test
  void totalOrder() {
    var g = chain(6);
    var e = g.getTorsionSetStrategy().getTorsionSetEncoder();
    List<TorsionSet> keys = new ArrayList<>();
    for (int i = 0; i < 27; i++)
      keys.add(new TorsionSet(new int[] {i % 3, i / 3 % 3, i / 9}, new int[4], e));
    for (int i = 0; i < 27; i++)
      for (int j = 0; j < 27; j++) {
        var a = keys.get(i);
        var b = new TorsionSet(keys.get(j));
        assertEquals(i == j, a.equals(b));
        assertEquals(Integer.compare(i, j), Integer.signum(a.compareTo(b)));
      }
  }

  @Test
  void probabilities() {
    for (int n = 4; n <= 6; n++) {
      var g = chain(n);
      var strategy = new TorsionSetStrategyLikelySystematic(g);
      int states = (int) Math.pow(3, n - 3);
      assertEquals(states, strategy.getPermutationCount());
      assertEquals(6, strategy.calculateCollisionTolerance());
      var seen = new TreeSet<TorsionSet>();
      double total = 0;
      for (int i = 0; i < states; i++) {
        var choice = strategy.createTorsionSet(null);
        assertNotNull(choice);
        assertTrue(seen.add(choice));
        double p = strategy.getContribution(choice);
        assertEquals(choice.getContribution(), p);
        assertTrue(p > 0 && p < 1);
        total += p;
      }
      assertEquals(1, total, 1e-12);
      assertNull(strategy.createTorsionSet(null));
      var limited = new TorsionSetStrategyLikelySystematic(g);
      limited.setMaxTotalCount(1);
      var a = limited.getNextTorsionSet(null, null);
      assertNotNull(a);
      assertNull(limited.getNextTorsionSet(a, null));
    }
  }

  @Test
  void randomChoices() {
    var g = chain(6);
    for (long seed = 1; seed <= 16; seed++) {
      var random = new TorsionSetStrategyRandom(g, false, seed);
      var oracle = new Random(seed);
      assertEquals(oracle.nextLong(), random.getRandom().nextLong());
      var first = random.createTorsionSet(null);
      var second = new TorsionSetStrategyRandom(g, false, seed);
      second.getRandom().nextLong();
      assertEquals(first, second.createTorsionSet(false));
      var adaptive = new TorsionSetStrategyAdaptiveRandom(g, true, true, seed);
      double best = 0;
      for (int i = 0; i < 27; i++) {
        int[] indexes = {i % 3, i / 3 % 3, i / 9};
        var choice = new TorsionSet(indexes, new int[4], adaptive.getTorsionSetEncoder());
        best = Math.max(best, adaptive.getContribution(choice));
      }
      assertEquals(best, adaptive.createTorsionSet(null).getContribution());
    }
  }

  @Test
  void likelihood() {
    for (boolean attachFirst : new boolean[] {true, false})
      for (double weight : new double[] {.125, .2, .5, 1}) {
        var t = zero(4);
        t.setContribution(weight);
        var c = new Conformer(new SmilesParser().parseMolecule("CCCC"));
        if (attachFirst) t.setConformer(c);
        double[][] matrix = {{0, 0}, {1.36, 0}};
        t.setCollisionStrain(1.36, matrix);
        if (!attachFirst) t.setConformer(c);
        assertSame(c, t.getConformer());
        assertSame(matrix, t.getCollisionStrainMatrix());
        assertEquals(weight / 10, c.getLikelihood(), 1e-15);
        t.setCollisionStrain(2.72, null);
        assertEquals(weight / 100, c.getLikelihood(), 1e-15);
        assertNull(t.getCollisionStrainMatrix());
      }
  }
}
