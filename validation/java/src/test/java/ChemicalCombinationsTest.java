import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.combinatorics.CombinationGenerator;
import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.synthon.SynthonReactor;
import com.actelion.research.chem.hyperspace.*;
import com.actelion.research.util.ListUtils;
import java.math.BigInteger;
import java.util.*;
import org.junit.jupiter.api.Test;

class ChemicalCombinationsTest {
  private static List<Integer> box(int[] a) {
    return Arrays.stream(a).boxed().toList();
  }

  @Test
  void subsetCounts() {
    // Pascal recurrence is independent of division and factorial calculations.
    BigInteger[] row = new BigInteger[97];
    Arrays.fill(row, BigInteger.ZERO);
    row[0] = BigInteger.ONE;
    for (int n = 0; n < row.length; n++) {
      for (int k = n; k > 0; k--) row[k] = row[k].add(row[k - 1]);
      for (int k = 0; k <= n; k++)
        assertEquals(row[k], CombinationGenerator.getBinomialCoefficient(n, k));
    }
    assertEquals(BigInteger.ONE, CombinationGenerator.getFactorial(0));
    assertEquals(new BigInteger("51090942171709440000"), CombinationGenerator.getFactorial(21));
    for (int n = 1; n <= 10; n++) {
      for (int k = 1; k <= n; k++) {
        List<Integer> expected = new ArrayList<>();
        for (int mask = 1; mask < (1 << n); mask++)
          if (Integer.bitCount(mask) == k) expected.add(mask);
        List<Integer> actual = new ArrayList<>();
        List<Integer> previous = null;
        for (int[] subset : CombinationGenerator.getAllOutOf(n, k)) {
          assertEquals(k, subset.length);
          int mask = 0;
          for (int j = 0; j < subset.length; j++) {
            assertTrue(subset[j] >= 0 && subset[j] < n);
            if (j > 0) assertTrue(subset[j - 1] < subset[j]);
            mask |= 1 << subset[j];
          }
          if (previous != null)
            assertTrue(Arrays.compare(ListUtils.toArrayInt(previous), subset) < 0);
          previous = box(subset);
          actual.add(mask);
        }
        Collections.sort(actual);
        assertEquals(expected, actual);
      }
      assertNull(CombinationGenerator.getAllOutOf(n, n + 1));
    }
  }

  @Test
  void anchoredCoordination() {
    // Fix one ligand on vertex zero. Each further ligand must have a distinct remaining site.
    for (int vertices = 4; vertices <= 6; vertices++)
      for (int occupied = 2; occupied <= vertices; occupied++) {
        int slots = vertices - 1;
        int k = occupied - 1;
        Set<List<Integer>> expected = new HashSet<>();
        for (int tuple = 0; tuple < (int) Math.pow(slots, k); tuple++) {
          int value = tuple;
          List<Integer> assignment = new ArrayList<>(List.of(0));
          for (int i = 0; i < k; i++) {
            assignment.add(1 + value % slots);
            value /= slots;
          }
          if (new HashSet<>(assignment).size() == occupied) expected.add(assignment);
        }
        Set<List<Integer>> actual = new HashSet<>();
        for (int[] subset : CombinationGenerator.getAllOutOf(slots, k)) {
          var orders = CombinationGenerator.getPermutations(subset, k);
          assertEquals(BigInteger.valueOf(orders.size()), CombinationGenerator.getFactorial(k));
          for (int[] order : orders) {
            List<Integer> assignment = new ArrayList<>(List.of(0));
            for (int v : order) assignment.add(v + 1);
            assertTrue(actual.add(assignment));
          }
        }
        assertEquals(expected, actual);
      }
    int[] group = {9, 17, 35, 53};
    var orders = CombinationGenerator.getPermutations(group, 3);
    assertArrayEquals(new int[] {9, 17, 35, 53}, orders.get(0));
    assertArrayEquals(group, orders.get(5));
    for (int[] order : orders) assertEquals(53, order[3]);
    group[3] = 0;
    assertEquals(53, orders.get(5)[3]);
  }

  @Test
  void productOrder() {
    for (int a = 1; a <= 4; a++)
      for (int b = 1; b <= 4; b++)
        for (int c = 1; c <= 4; c++) {
          int[] sizes = {a, b, c};
          List<List<Integer>> expected = new ArrayList<>();
          for (int i = 0; i < a; i++)
            for (int j = 0; j < b; j++) for (int k = 0; k < c; k++) expected.add(List.of(i, j, k));
          var pools =
              List.of(
                  ListUtils.createIndexList(a),
                  ListUtils.createIndexList(b),
                  ListUtils.createIndexList(c));
          var raw = pools.stream().map(ListUtils::toArrayInt).toList();
          assertEquals(expected, CombinationGenerator.cartesianProduct(pools));
          assertEquals(expected, CombinationGenerator.getCombinations(sizes));
          assertEquals(
              expected,
              CombinationGenerator.getCombinations(raw).stream()
                  .map(ChemicalCombinationsTest::box)
                  .toList());
        }
    var labels =
        CombinationGenerator.getCombinations(List.of(new int[] {9, 17}, new int[] {6, 6, 8}));
    assertEquals(
        List.of(
            List.of(9, 6),
            List.of(9, 6),
            List.of(9, 8),
            List.of(17, 6),
            List.of(17, 6),
            List.of(17, 8)),
        labels.stream().map(ChemicalCombinationsTest::box).toList());
    labels.get(0)[1] = 0;
    assertArrayEquals(new int[] {9, 6}, labels.get(1));
    assertTrue(CombinationGenerator.cartesianProduct(List.of(List.of(1), List.of())).isEmpty());
    assertTrue(CombinationGenerator.getCombinations(new int[] {2, 0, 3}).isEmpty());
    assertThrows(
        RuntimeException.class,
        () -> CombinationGenerator.getCombinations(new int[] {50000, 50000}));
  }

  private static SimpleSynthon buildingBlock(String label, String smiles, String slot) {
    return new SimpleSynthon(
        new SmilesParser().parseMolecule(smiles).getIDCode(), label, "join", slot);
  }

  @Test
  void reagentGrid() {
    var first = List.of(buildingBlock("methyl", "C[U]", "A"), buildingBlock("ethyl", "CC[U]", "A"));
    var second =
        List.of(
            buildingBlock("amine", "[U]N", "B"),
            buildingBlock("alcohol", "[U]O", "B"),
            buildingBlock("fluoride", "[U]F", "B"));
    var hit =
        new SimpleCombinatorialHit(
            "join",
            new SimpleSynthon[][] {
              first.toArray(SimpleSynthon[]::new), second.toArray(SimpleSynthon[]::new)
            });
    List<String> identities = new ArrayList<>();
    var join = CombinationGenerator.cartesianProduct(List.of(first, second));
    for (int i = 0; i < join.size(); i++) {
      var pair = join.get(i);
      var molecules = new ArrayList<StereoMolecule>();
      for (int slot = 0; slot < 2; slot++) {
        var synthon = pair.get(slot);
        assertSame(hit.synthons[slot][slot == 0 ? i / 3 : i % 3], synthon);
        assertEquals(hit.rxnId, synthon.rxnId);
        assertEquals(slot == 0 ? "A" : "B", synthon.synthonSet);
        molecules.add(new IDCodeParser().getCompactMolecule(synthon.idcode));
      }
      var product = SynthonReactor.react(molecules);
      product.ensureHelperArrays(Molecule.cHelperNeighbours);
      assertEquals(i / 3 + 2, product.getAtoms());
      assertEquals(i / 3 + 1, product.getBonds());
      int end = 7 + i % 3;
      int carbons = 0, terminals = 0;
      for (int j = 0; j < product.getAtoms(); j++) {
        if (product.getAtomicNo(j) == 6) carbons++;
        if (product.getAtomicNo(j) == end && product.getConnAtoms(j) == 1) terminals++;
      }
      assertEquals(i / 3 + 1, carbons);
      assertEquals(1, terminals);
      identities.add(product.getIDCode());
    }
    assertEquals(6, new HashSet<>(identities).size());
    var ids = join.get(1).stream().map(s -> s.synthonId).toList();
    assertTrue(ListUtils.equals(ids, List.of("methyl", "alcohol")));
    assertFalse(ListUtils.equals(ids, List.of("alcohol", "methyl")));
    assertFalse(ListUtils.equals(ids, List.of("methyl")));
    assertEquals("methyl; alcohol", ListUtils.toString(ids));
    assertEquals("0; 1", ListUtils.toStringInteger(List.of(0, 1)));
  }
}
