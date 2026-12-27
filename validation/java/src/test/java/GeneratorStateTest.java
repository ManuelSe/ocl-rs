import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.math.BigInteger;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;
import org.openmolecules.chem.conf.so.SelfOrganizedConformer;

class GeneratorStateTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  private static ConformerGenerator chain(int carbons, boolean steps) {
    var g = new ConformerGenerator(123, RigidFragmentCache.createInstance(null), false);
    assertTrue(g.initializeConformers(mol("C".repeat(carbons)), 1, 40, steps));
    assertEquals(carbons - 3, g.getRotatableBondCount());
    assertEquals(carbons - 2, g.getRigidFragments().length);
    for (var b : g.getRotatableBonds()) assertEquals(steps ? 6 : 3, b.getTorsionCount());
    for (var f : g.getRigidFragments()) assertEquals(1, f.getConformerCount());
    return g;
  }

  private static int[] at(int length, int position, int value) {
    int[] a = new int[length];
    a[position] = value;
    return a;
  }

  @Test
  void shortRules() {
    var g = chain(6, false);
    var s = g.getTorsionSetStrategy();
    var e = s.getTorsionSetEncoder();
    var t = new TorsionSet(new int[] {1, 2, 0}, new int[4], e);
    var copy = new TorsionSet(t);
    assertEquals("1,2,0;0,0,0,0", t.toString());
    assertEquals(t, copy);
    assertNotSame(t.getTorsionIndexes(), copy.getTorsionIndexes());
    assertNotSame(t.getConformerIndexes(), copy.getConformerIndexes());
    assertArrayEquals(new long[] {9}, e.encode(t.getTorsionIndexes(), t.getConformerIndexes()));
    t.setCollisionStrain(4.5, null);
    t.setUsed();
    assertEquals(0, copy.getCollisionStrainSum());
    assertFalse(copy.isUsed());
    var narrow = new TorsionSetEliminationRule(t.getTorsionIndexes(), new int[] {0, 1}, 4, e);
    var broad = new TorsionSetEliminationRule(t.getTorsionIndexes(), new int[] {0}, 3, e);
    assertTrue(broad.isCovered(narrow));
    assertFalse(narrow.isCovered(broad));
    assertTrue(narrow.isMoreGeneral(broad));
    assertEquals(4.5, t.getCollisionStrainIfMatches(broad));
    var other = new TorsionSetEliminationRule(new int[3], new int[] {0}, 7, e);
    assertEquals(0, t.getCollisionStrainIfMatches(other));
    assertFalse(other.isCovered(narrow));
    var wrapper = new TorsionSetWithEliminationRuleStrain(t, 2);
    assertSame(t, wrapper.getTorsionSet());
    assertEquals(2, wrapper.getRuleStrain());
    assertTrue(wrapper.equals(new TorsionSetWithEliminationRuleStrain(copy, 2)));
    assertTrue(wrapper.compareTo(new TorsionSetWithEliminationRuleStrain(t, 3)) < 0);
  }

  // conformergen-001
  @Test
  void wideRules() {
    var g = chain(37, false);
    var e = g.getTorsionSetStrategy().getTorsionSetEncoder();
    int[] fragments = new int[35];
    assertEquals(2, e.getEncodingLongCount());
    var keys = new TreeSet<TorsionSet>();
    for (int i = 0; i < 34; i++) {
      int[] t = at(34, i, 1);
      keys.add(new TorsionSet(t, fragments, e));
      if (!PIN) {
        long[] expected = new long[2];
        expected[i / 32] = 1L << (2 * (i % 32));
        assertArrayEquals(expected, e.encode(t, fragments));
      }
    }
    assertEquals(PIN ? 17 : 34, keys.size());
    assertArrayEquals(new long[] {PIN ? 1 : 1L << 32, 0}, e.encode(at(34, 16, 1), fragments));
    assertArrayEquals(new long[] {0, PIN ? 1 : 4}, e.encode(at(34, 33, 1), fragments));
    int[] high = at(34, 31, 2);
    var rule = new TorsionSetEliminationRule(high, new int[] {31}, 2.5, e);
    assertArrayEquals(new long[] {3L << 62, 0}, rule.getMask());
    assertEquals(PIN ? Integer.MIN_VALUE : Long.MIN_VALUE, rule.getData()[0]);
    var base = g.getBaseConformer(fragments);
    assertEquals(
        PIN ? " rb: ti: () 2.5" : " rb:31 ti:2 (" + base.getTorsion(31, 2) + ") 2.5",
        e.createRuleString(rule, base));
    var marked = new TorsionSetEliminationRule(at(34, 16, 1), new int[] {16}, 2, e);
    var first = new TorsionSet(new int[34], fragments, e);
    first.setCollisionStrain(9, null);
    assertEquals(PIN ? 9 : 0, first.getCollisionStrainIfMatches(marked));
    // A zero-width fragment after exactly 64 bits must not alias bit zero.
    var full =
        new TorsionSetEncoder(g.getRigidFragments(), Arrays.copyOf(g.getRotatableBonds(), 32));
    var low = new TorsionSetEliminationRule(at(32, 0, 1), new int[] {0}, 1, full);
    assertEquals(PIN, full.isMaskSet(low, 32));
    var pair = twoChoices();
    var repeated = new RigidFragment[66];
    Arrays.fill(repeated, pair);
    var f = new TorsionSetEncoder(repeated, new RotatableBond[0]);
    assertArrayEquals(new long[] {PIN ? 1 : 1L << 32, 0}, f.encode(new int[0], at(66, 32, 1)));
    assertArrayEquals(new long[] {0, PIN ? 1 : 2}, f.encode(new int[0], at(66, 65, 1)));
  }

  private static RigidFragment twoChoices() {
    var c = new SelfOrganizedConformer(mol("CC"));
    int[] ids = {0, 1};
    return new RigidFragment(
        2,
        ids,
        ids,
        ids,
        ids,
        new SelfOrganizedConformer[] {c, new SelfOrganizedConformer(c)},
        new double[] {.75, .25});
  }

  @Test
  void sampling() {
    var r = twoChoices();
    assertSame(r.getCoreCoordinates(0, 0), r.getConformer(0).getCoordinates(0));
    assertEquals(0, r.getMostLikelyConformerIndex());
    for (int stage = 0; stage <= 2; stage++) {
      int first = 0;
      for (int i = 0; i < 80; i++)
        if (r.getLikelyRandomConformerIndex((i + .5) / 80, stage * .5) == 0) first++;
      assertEquals(60 - stage * 10, first);
    }
    for (boolean steps : new boolean[] {false, true}) {
      var g = chain(4, steps);
      var base = g.getBaseConformer(new int[2]);
      var s = g.getTorsionSetStrategy();
      int count = steps ? 6 : 3;
      assertEquals(count, g.getPotentialConformerCount());
      assertArrayEquals(
          steps ? new short[] {0, 60, 120, 180, 240, 300} : new short[] {68, 180, 292},
          base.getRotatableBonds()[0].getDefaultTorsions());
      double sum = 0;
      for (int i = 0; i < count; i++) {
        var set = s.createTorsionSet(null);
        assertEquals(i, set.getTorsionIndexes()[0]);
        assertEquals(base.getTorsionLikelyhood(0, i), set.getContribution(), 1e-12);
        sum += set.getContribution();
      }
      assertEquals(1, sum, 1e-12);
      assertNull(s.createTorsionSet(null));
    }
  }

  @Test
  void diagnosticLifecycle() {
    var g = new ConformerGenerator(123, null, false);
    g.setDiagnosticMode(true);
    g.setTimeOut(0);
    g.setUseSelfOrganizerIfAllFails(false);
    assertTrue(g.initializeConformers(mol("CCCC"), 1, 3, false));
    var d = g.getDiagnostics();
    assertEquals(2, d.getRigidFragmentCount());
    assertEquals(1, d.getRotatableBondCount());
    assertEquals(1, d.getRigidFragmentLikelyhood(1, 0));
    var base = g.getBaseConformer(new int[2]);
    assertEquals(0, base.getDerivedConformerCount());
    for (int i = 0; i < 3; i++) {
      TorsionSet[] out = new TorsionSet[1];
      var c = g.getNextConformer(out);
      assertNotNull(c);
      assertEquals(i + 1, base.getDerivedConformerCount());
      assertEquals(i + 1, d.getDiagnostics().size());
      var row =
          d.getDiagnostics().stream()
              .filter(x -> c.getName().equals(x.getName()))
              .findFirst()
              .orElseThrow();
      assertTrue(row.isSuccess());
      assertNotNull(row.getIDCode());
      assertNotNull(row.getCoords());
      assertEquals(c.getLikelihood(), row.getLikelihood());
      assertArrayEquals(out[0].getTorsionIndexes(), row.getTorsionIndexes());
      assertArrayEquals(out[0].getConformerIndexes(), row.getRigidFragmentIndexes());
      assertEquals(c.getBondTorsion(g.getRotatableBonds()[0].getBond()), row.getFixedTorsions()[0]);
      assertTrue(row.getEliminationRules().isEmpty());
      assertTrue(row.getCollisionIntensity() >= 0);
      assertNotNull(row.getCollisionLog());
      if (row.getCollisionAtoms() != null) assertEquals(2, row.getCollisionAtoms().length);
    }
    assertNull(g.getNextConformer());
    assertTrue(d.getExitReason().contains("maxTotal(3)"));
    assertEquals(3, g.getConformerCount());
    assertEquals(0, g.getTorsionSetStrategy().getFailureCount());
    assertSame(base, g.getBaseConformerMap().firstEntry().getValue());
  }

  // conformergen-002
  @Test
  void reinitialize() {
    var g = new ConformerGenerator(123, null, false);
    g.setDiagnosticMode(true);
    assertTrue(g.initializeConformers(mol("CCCC")));
    assertNotNull(g.getNextConformerAsMolecule(null));
    var previous = g.getTorsionSetStrategy();
    var diagnostics = g.getDiagnostics();
    var map = g.getBaseConformerMap();
    var fragments = g.getRigidFragments();
    assertEquals(3, g.getPotentialConformerCount());
    assertTrue(g.initializeConformers(mol("CC")));
    assertEquals(0, g.getRotatableBondCount());
    assertEquals(0, g.getConformerCount());
    assertEquals(PIN ? 3 : 1, g.getPotentialConformerCount());
    assertSame(PIN ? previous : null, g.getTorsionSetStrategy());
    assertSame(PIN ? diagnostics : null, g.getDiagnostics());
    assertSame(PIN ? map : null, g.getBaseConformerMap());
    assertSame(PIN ? fragments : null, g.getRigidFragments());
    assertEquals(8, g.getNextConformer().getSize());
    g.setDiagnosticMode(false);
    assertTrue(g.initializeConformers(mol("CCCCC")));
    assertSame(PIN ? diagnostics : null, g.getDiagnostics());
    assertEquals(9, g.getPotentialConformerCount());
    assertNotSame(previous, g.getTorsionSetStrategy());
    var strained = new ConformerGenerator(123, RigidFragmentCache.createInstance(null), false);
    assertTrue(strained.initializeConformers(mol("CC(C)(C)CC(C)(C)C"), 1, 1, false));
    assertNull(strained.getNextConformer());
    assertTrue(strained.initializeConformers(mol("CCCC")));
    assertEquals(PIN, strained.getNextConformer() == null);
  }

  @Test
  void freshRigid() {
    for (var g :
        new ConformerGenerator[] {
          new ConformerGenerator(),
          new ConformerGenerator(false),
          new ConformerGenerator(123, false),
          new ConformerGenerator(123, new RigidFragmentProvider(123, null, false))
        }) {
      assertTrue(g.initializeConformers(mol("CC")));
      assertEquals(1, g.getPotentialConformerCount());
      assertNull(g.getTorsionSetStrategy());
      assertNull(g.getBaseConformerMap());
      assertNull(g.getRigidFragments());
    }
    var g = new ConformerGenerator(123, null, false);
    var m = mol("CCCC");
    assertSame(m, g.getOneConformerAsMolecule(m));
    assertEquals(14, m.getAllAtoms());
  }

  private static void learn(double strain, boolean rejected) {
    var g = new ConformerGenerator(123, null, false);
    assertTrue(g.initializeConformers(mol("CCCCC"), 1, 9, false));
    var s = g.getTorsionSetStrategy();
    var first = s.getNextTorsionSet(null, null);
    assertArrayEquals(new int[2], first.getTorsionIndexes());
    first.setCollisionStrain(strain, new double[][] {null, null, {0, strain}});
    var next = s.getNextTorsionSet(first, null);
    int bond = s.getBondsBetweenFragments(2, 1)[0];
    var rules = g.getBaseConformer(new int[3]).getEliminationRules();
    assertEquals(1, rules.size());
    assertEquals(strain, rules.get(0).getCollisionIntensity());
    assertTrue(s.getTorsionSetEncoder().isMaskSet(rules.get(0), bond));
    assertEquals(rejected, next.getTorsionIndexes()[bond] != first.getTorsionIndexes()[bond]);
    assertEquals(rejected ? 2 : 1, s.getFailureCount());
    assertEquals(rejected ? 3 : 2, s.getTorsionSetCount());
    assertEquals(0, next.getCollisionStrainSum());
    if (strain >= 6) assertSame(first, s.getBestCollidingTorsionIndexes());
  }

  @Test
  void belowTolerance() {
    learn(4, false);
  }

  // conformergen-003
  @Test
  void learnedRules() {
    var limited = new ConformerGenerator(123, null, false);
    limited.setDiagnosticMode(true);
    assertTrue(limited.initializeConformers(mol("CCCCC"), 1, 1, false));
    var strategy = limited.getTorsionSetStrategy();
    var diagnostics = limited.getDiagnostics();
    limited
        .getBaseConformer(new int[3])
        .getEliminationRules()
        .add(
            new TorsionSetEliminationRule(
                new int[2], new int[] {0}, 7, strategy.getTorsionSetEncoder()));
    var candidate = strategy.getNextTorsionSet(null, diagnostics);
    assertEquals(PIN, candidate != null);
    assertEquals(PIN ? null : "maxTotal(1) reached B; collisions:1", diagnostics.getExitReason());
    assertEquals(1, strategy.getTorsionSetCount());
    var hexane = new ConformerGenerator(123, RigidFragmentCache.createInstance(null), false);
    hexane.setDiagnosticMode(true);
    assertTrue(hexane.initializeConformers(mol("CCCCCC"), 1, 80, true));
    var unique = new HashSet<String>();
    for (int i = 0; i <= 80; i++) {
      var set = new TorsionSet[1];
      if (hexane.getNextConformer(set) == null) break;
      assertTrue(unique.add(set[0].toString()));
    }
    assertEquals(32, unique.size());
    assertEquals(80, hexane.getTorsionSetStrategy().getTorsionSetCount());
    assertEquals(PIN ? 80 : 70, hexane.getDiagnostics().getDiagnostics().size());
    learn(7, !PIN);
    learn(6, !PIN);
    var g = chain(6, false);
    var rules = g.getBaseConformer(new int[4]).getEliminationRules();
    var s = g.getTorsionSetStrategy();
    for (int b : new int[] {0, 1})
      rules.add(
          new TorsionSetEliminationRule(new int[3], new int[] {b}, 3.5, s.getTorsionSetEncoder()));
    var first = s.getNextTorsionSet(null, null);
    assertEquals(PIN, Arrays.equals(new int[3], first.getTorsionIndexes()));
    assertEquals(PIN, s.getFailureCount() == 0);
  }

  private static BigInteger permutations(int bonds, boolean steps) {
    var g = chain(bonds + 3, steps);
    var count = BigInteger.valueOf(steps ? 6 : 3).pow(bonds);
    int observed = g.getPotentialConformerCount();
    assertEquals(observed, g.getTorsionSetStrategy().getPermutationCount());
    var max = BigInteger.valueOf(Integer.MAX_VALUE);
    int expected = count.min(max).intValueExact();
    if (PIN && count.compareTo(max) > 0 && count.intValue() > 0) expected = count.intValue();
    assertEquals(expected, observed);
    return count;
  }

  @Test
  void exactPermutations() {
    assertEquals(1162261467, permutations(19, false).intValueExact());
    assertEquals(60466176, permutations(10, true).intValueExact());
  }

  // conformergen-004
  @Test
  void permutationOverflow() {
    assertEquals(10460353203L, permutations(21, false).longValueExact());
    permutations(20, false);
    permutations(13, true);
    permutations(41, false);
  }
}
