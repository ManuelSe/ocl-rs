import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorWeightsHelper;
import com.actelion.research.chem.descriptor.flexophore.generator.CreatorMolDistHistViz;
import com.actelion.research.chem.descriptor.flexophore.redgraph.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SubgraphPreparationTest {
  private static final boolean PIN = true;

  private static Molecule3D fresh(String s) {
    return new Molecule3D(new SmilesParser().parseMolecule(s));
  }

  private static List<List<Integer>> groups(List<SubGraphIndices> input) {
    List<List<Integer>> out = new ArrayList<>();
    for (SubGraphIndices group : input)
      out.add(Arrays.stream(group.getAtomIndices()).sorted().boxed().toList());
    out.sort(Comparator.comparingInt(a -> a.get(0)));
    return out;
  }

  private static int[] weights(Molecule3D m) {
    return new DescriptorWeightsHelper().calcCategory4WeightsFlexophore(m);
  }

  private static final List<List<Integer>> ENDS = List.of(List.of(0, 1), List.of(3, 4));

  @Test
  void pentane() {
    SubGraphExtractor ex = new SubGraphExtractor();
    assertEquals(PIN ? List.of() : ENDS, groups(ex.extract(fresh("CCCCC"))));
    assertEquals(
        PIN ? List.of() : ENDS,
        groups(new CreatorMolDistHistViz().getSubGraphIndices(fresh("CCCCC"))));
    assertArrayEquals(
        PIN ? new int[] {1, 1, 1, 1, 1} : new int[] {2, 2, 1, 2, 2}, weights(fresh("CCCCC")));
    assertEquals(
        ENDS, groups(ex.extractAliphaticRingsAndEndStandingAliphaticGroups(fresh("CCCCC"))));
  }

  @Test
  void edited() {
    Molecule3D m = fresh("CCCC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.addBond(3, m.addAtom(6), Molecule.cBondTypeSingle);
    assertEquals(PIN ? List.of(List.of(0, 1)) : ENDS, groups(new SubGraphExtractor().extract(m)));
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(ENDS, groups(new SubGraphExtractor().extract(m)));
  }

  @Test
  void rings() {
    for (String s : List.of("c1ccccc1", "C1CCCCC1")) {
      assertEquals(
          List.of(List.of(0, 1, 2, 3, 4, 5)),
          groups(SubGraphExtractor.getSmallRingsWithConnEndStanding(fresh(s))));
      if (PIN) {
        assertThrows(NullPointerException.class, () -> weights(fresh(s)));
        assertThrows(
            NullPointerException.class,
            () -> new CreatorMolDistHistViz().getSubGraphIndices(fresh(s)));
      } else {
        assertArrayEquals(new int[] {2, 2, 2, 2, 2, 2}, weights(fresh(s)));
        assertEquals(
            List.of(List.of(0, 1, 2, 3, 4, 5)),
            groups(new CreatorMolDistHistViz().getSubGraphIndices(fresh(s))));
      }
    }
  }

  @Test
  void prepared() {
    SubGraphExtractor ex = new SubGraphExtractor();
    for (int level :
        new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
      Molecule3D m = fresh("CCCCC");
      m.ensureHelperArrays(level);
      assertEquals(ENDS, groups(ex.extract(m)));
      assertArrayEquals(new int[] {2, 2, 1, 2, 2}, weights(m));
      Molecule3D ring = fresh("c1ccccc1");
      ring.ensureHelperArrays(level);
      assertEquals(List.of(List.of(0, 1, 2, 3, 4, 5)), groups(ex.extract(ring)));
      assertArrayEquals(new int[] {2, 2, 2, 2, 2, 2}, weights(ring));
      assertArrayEquals(new int[] {2, 1, 1, 2}, weights(fresh("NCCO")));
    }
  }

  @Test
  void explicitHydrogen() {
    Molecule3D m = new Molecule3D(6, 5);
    m.addAtom(1);
    m.setPartialCharge(0, 0.125);
    for (int i = 1; i <= 5; i++) {
      m.addAtom(6);
      m.setAtomName(i, "C" + i);
      m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    var groups = groups(new SubGraphExtractor().extract(m));
    if (PIN) {
      assertTrue(groups.isEmpty());
      assertEquals(1, m.getAtomicNo(0));
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      groups = groups(new SubGraphExtractor().extract(m));
    }
    assertEquals(6, m.getAllAtoms());
    assertEquals(5, m.getAtoms());
    assertEquals(1, m.getAtomicNo(5));
    assertEquals(0.125, m.getPartialCharge(5));
    Set<Set<String>> labels = new HashSet<>();
    for (List<Integer> group : groups) {
      Set<String> names = new HashSet<>();
      for (int i : group) names.add(m.getAtomName(i));
      labels.add(names);
    }
    assertEquals(Set.of(Set.of("C1", "C2"), Set.of("C4", "C5")), labels);
    int[] w = weights(m);
    assertEquals(5, w.length);
    for (int i = 0; i < w.length; i++) assertEquals(m.getAtomName(i).equals("C3") ? 1 : 2, w[i]);
  }
}
