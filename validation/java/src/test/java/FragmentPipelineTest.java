import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.hyperspace.BitSetTree.*;
import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.*;
import com.actelion.research.chem.shredder.Fragment;
import com.actelion.research.util.Pipeline;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentPipelineTest {
  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static BitArray128 mask(int... indices) {
    var bits = new BitArray128();
    for (int i : indices) bits.setBit(i);
    return bits;
  }

  private static List<FragmentDefinedByBondsIdCode> run(
      RunBondVector2IdCode worker, List<IBitArray> selection) {
    var in = new Pipeline<IBitArray>(selection);
    var out = new Pipeline<FragmentDefinedByBondsIdCode>();
    worker.init(in, out);
    assertFalse(worker.isEndOfRunReached());
    worker.run();
    assertTrue(worker.isEndOfRunReached());
    assertTrue(in.wereAllDataFetched());
    assertEquals(selection.size(), out.sizePipe());
    out.setAllDataIn(); // The caller marks completion after all workers have returned.
    var results = out.pollAll();
    for (int i = 0; i < selection.size(); i++)
      for (int b = 0; b < 2; b++)
        assertEquals(selection.get(i).isBitSet(b), results.get(i).getBitArray().isBitSet(b));
    return results;
  }

  @Test
  void bondSelection() {
    var ethanol = mol("CCO");
    int cc = ethanol.getBond(0, 1), co = ethanol.getBond(1, 2);
    var worker = new RunBondVector2IdCode(ethanol);
    ethanol.setAtomicNo(2, 7);
    var list = run(worker, List.of(mask(co), mask(cc), mask(cc, co), mask(co)));
    var expected = List.of("CO", "CC", "CCO", "CO");
    for (int i = 0; i < list.size(); i++) {
      var entry = list.get(i);
      var product = new IDCodeParser().getCompactMolecule(entry.getIdCode());
      assertEquals(i == 2 ? 2 : 1, entry.getBitsSet());
      assertEquals(entry.getBitsSet(), product.getBonds());
      product.setFragment(false);
      assertEquals(mol(expected.get(i)).getIDCode(), product.getIDCode());
    }
    assertTrue(run(worker, List.of()).isEmpty());
    assertEquals(list.get(0).getIdCode(), run(worker, List.of(mask(co))).get(0).getIdCode());
    assertEquals(mol("CCN").getIDCode(), ethanol.getIDCode());
  }

  @Test
  void sampleCounts() {
    var propane = mol("CCC");
    var worker = new RunBondVector2IdCode(propane);
    var singles = run(worker, List.of(mask(0), mask(1)));
    var both = run(worker, List.of(mask(0, 1)));
    var unique = new HashSet<Fragment>();
    for (var e : singles) {
      var fragment = new Fragment(e.getIdCode());
      fragment.setMol(new IDCodeParser().getCompactMolecule(e.getIdCode()));
      fragment.setSize(e.getBitsSet());
      assertEquals(1, fragment.getMol().getBonds());
      assertEquals(1, fragment.getSize());
      assertTrue(fragment.equals(new Fragment(e.getIdCode(), "")));
      assertFalse(fragment.equals(new Fragment(both.get(0).getIdCode())));
      assertFalse(fragment.equals(e.getIdCode()));
      unique.add(fragment);
    }
    assertEquals(1, unique.size());
    // Deliberately use an upper bound as the estimate to distinguish the counters.
    var one = new ModelSampleFragments(1, unique.size(), singles.size());
    var two = new ModelSampleFragments(2);
    assertEquals(0, two.getUniqueFragments());
    assertEquals(0, two.getUniqueFragmentsEstimated());
    two.setUniqueFragmentsEstimated(both.size());
    var grouped = new ArrayList<>(List.of(two, one));
    grouped.sort(ModelSampleFragments.getComparatorBonds());
    assertEquals(List.of(one, two), grouped);
    assertEquals(
        0, ModelSampleFragments.getComparatorBonds().compare(one, new ModelSampleFragments(1)));
    assertEquals(1, one.getBondsFragment());
    assertEquals(1, one.getUniqueFragments());
    assertEquals(2, one.getUniqueFragmentsEstimated());
    assertEquals(1, two.getUniqueFragmentsEstimated());
    assertTrue(one.toString().contains("uniqueFragments=1"));
    assertTrue(one.toString().contains("uniqueFragmentsEstimated=2"));
  }

  @Test
  void subsetWitness() {
    var zero = new BitSet();
    var first = BitSet.valueOf(new long[] {1});
    var acrossWords = BitSet.valueOf(new long[] {1, 1});
    var missing = BitSet.valueOf(new long[] {0, 2});
    var leaf =
        new Node(
            -1,
            zero,
            zero,
            null,
            null,
            List.of(new BitSetWithRow(first, 5), new BitSetWithRow(acrossWords, 9)));
    var witness = new Node[1];
    for (var query : List.of(zero, first, acrossWords, missing)) {
      var before = (BitSet) query.clone();
      assertEquals(query != missing, leaf.testSubset(query, witness));
      if (query == missing) assertNull(witness[0]);
      else assertSame(leaf, witness[0]);
      assertEquals(before, query);
    }
  }
}
