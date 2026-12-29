import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.redgraph.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SmallRingGroupTest {
  private static final boolean PIN = true;

  private static StereoMolecule parsed(String smiles, boolean reverse) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(42);
    var m = p.parseMolecule(smiles);
    if (reverse)
      for (int i = 0; i < m.getAllAtoms() / 2; i++) m.swapAtoms(i, m.getAllAtoms() - 1 - i);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void check(
      StereoMolecule m, boolean reverse, List<SubGraphIndices> groups, String... expected) {
    // One digit per original SMILES atom index in these small examples.
    var actual = new TreeSet<String>();
    for (SubGraphIndices g : groups) {
      var indices = new TreeSet<Integer>();
      for (int a : g.getAtomIndices()) {
        assertTrue(a >= 0 && a < m.getAtoms());
        assertTrue(indices.add(reverse ? m.getAtoms() - 1 - a : a));
      }
      var key = new StringBuilder();
      for (int i : indices) key.append(i);
      assertTrue(actual.add(key.toString()));
    }
    assertEquals(Set.of(expected), actual);
  }

  @Test
  void topology() {
    var e = new SubGraphExtractor();
    for (boolean r : new boolean[] {false, true}) {
      // The fused six-membered rings share only one edge, the bridged rings share three atoms.
      var fused = parsed("C1CCC2CCCCC2C1", r);
      check(
          fused, r, SubGraphExtractor.getSmallRingsWithConnEndStanding(fused), "012389", "345678");
      check(fused, r, e.extract(fused), "012389", "345678");
      var bridge = parsed("C1CC2CCC1C2", r);
      check(bridge, r, e.extract(bridge), "0123456");
      var seven = parsed("C1CCCCCC1", r);
      check(seven, r, SubGraphExtractor.getSmallRingsWithConnEndStanding(seven));
      check(seven, r, e.extract(seven), "0123456");
      var ketone = parsed("C1CCCCC1=O", r);
      check(ketone, r, e.extract(ketone), "56", "0123456");
      var labelled = parsed("[2H]C1CCCCC1", r);
      check(labelled, r, SubGraphExtractor.getSmallRingsWithConnEndStanding(labelled), "123456");
      var chain = parsed("CCCCCCC", r);
      check(chain, r, e.extract(chain), "01", "56");
      var acetamide = parsed("CC(N)=O", r);
      check(acetamide, r, e.extract(acetamide), "0123");
    }
  }

  @Test
  void aliphaticControls() {
    var e = new SubGraphExtractor();
    for (boolean r : new boolean[] {false, true}) {
      for (String s : List.of("c1ccccc1", "N1CCCCC1", "C1CCCCC1=O")) {
        var m = parsed(s, r);
        check(m, r, e.extractAliphaticRingsAndEndStandingAliphaticGroups(m));
      }
      var methyl = parsed("CC1CCCCC1", r);
      check(methyl, r, e.extractAliphaticRingsAndEndStandingAliphaticGroups(methyl), "0123456");
      var ethyl = parsed("c1ccccc1CC", r);
      check(ethyl, r, e.extractAliphaticRingsAndEndStandingAliphaticGroups(ethyl), "67");
      var fused = parsed("c1ccc2CCCc2c1", r);
      check(fused, r, e.extractAliphaticRingsAndEndStandingAliphaticGroups(fused), "34567");
    }
  }

  private static void threshold(String smiles, int size, int aromatic) {
    var e = new SubGraphExtractor();
    for (boolean r : new boolean[] {false, true}) {
      var m = parsed(smiles, r);
      String before = m.getIDCode();
      List<SubGraphIndices> all = e.extract(m);
      assertEquals(1, all.size());
      assertEquals(size, all.get(0).getNumIndices());
      assertEquals(
          aromatic, Arrays.stream(all.get(0).getAtomIndices()).filter(m::isAromaticAtom).count());
      var filtered = e.extractAliphaticRingsAndEndStandingAliphaticGroups(m);
      assertEquals(PIN ? 1 : 0, filtered.size());
      if (PIN) assertEquals(size, filtered.get(0).getNumIndices());
      assertEquals(before, new Canonizer(m).getIDCode());
    }
  }

  @Test
  void aromaticFraction() {
    assertAll(
        () -> threshold("Cc1ccccc1", 7, 6),
        () -> threshold("Cc1ccc(C)cc1", 8, 6),
        () -> threshold("Cc1c(C)c(C)c(C)c(C)c1C", 12, 6));
  }
}
