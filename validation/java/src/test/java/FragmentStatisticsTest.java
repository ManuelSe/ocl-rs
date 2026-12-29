import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mcs.ListWithIntVec;
import com.actelion.research.chem.mcs.ModelSampleFragments;
import com.actelion.research.chem.properties.complexity.UniqueFragmentEstimator;
import java.util.HashSet;
import java.util.Set;
import org.junit.jupiter.api.Test;

class FragmentStatisticsTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String smiles) {
    StereoMolecule m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  // Enumerate the powerset, independently testing connectivity in each selected edge set.
  private static Set<Integer> connected(StereoMolecule m, int size) {
    Set<Integer> expected = new HashSet<>();
    for (int mask = 1; mask < (1 << m.getBonds()); mask++) {
      if (Integer.bitCount(mask) != size) continue;
      int reached = 1 << m.getBondAtom(0, Integer.numberOfTrailingZeros(mask));
      int remaining = mask;
      int before;
      do {
        before = remaining;
        for (int b = 0; b < m.getBonds(); b++) {
          if ((remaining & (1 << b)) == 0) continue;
          int endpoints = (1 << m.getBondAtom(0, b)) | (1 << m.getBondAtom(1, b));
          if ((reached & endpoints) != 0) {
            reached |= endpoints;
            remaining ^= 1 << b;
          }
        }
      } while (remaining != before);
      if (remaining == 0) expected.add(mask);
    }
    return expected;
  }

  private static Set<Integer> masks(UniqueFragmentEstimator e, int size) {
    Set<Integer> actual = new HashSet<>();
    for (ListWithIntVec result : e.get(size)) {
      assertEquals(size, result.size());
      assertEquals(size, result.getBitsSet());
      int mask = 0;
      for (int j = 0; j < size; j++) {
        int bond = result.get(j);
        assertTrue(bond >= 0 && bond < 31 && result.isBitSet(bond));
        mask |= 1 << bond;
      }
      assertEquals(size, Integer.bitCount(mask));
      assertTrue(actual.add(mask));
    }
    assertFalse(e.isCapacityLimitBreakes());
    return actual;
  }

  private static StereoMolecule withHydrogen(int length, int mass, int level) {
    var m = molecule("C".repeat(length));
    int h = m.addAtom(1);
    m.setAtomMass(h, mass);
    m.addBond(0, h, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(level);
    return m;
  }

  @Test
  void connectedSetsAndReuse() {
    var e = new UniqueFragmentEstimator(1000);
    assertEquals(8, UniqueFragmentEstimator.getSizeArrayLIV());
    for (String smiles : new String[] {"CCCCCC", "CC(C)COC", "C1CCCCC1", "CCC.OCC", "C1C2CC12"}) {
      var m = molecule(smiles);
      // At b-1 both the original and corrected code start from every bond.
      int limit = m.getBonds() - 1;
      e.set(m, limit);
      var error = assertThrows(RuntimeException.class, () -> e.get(1));
      assertTrue(error.getMessage().contains("generateFragments"));
      e.generateFragments();
      assertTrue(e.get(0).isEmpty());
      for (int k = 1; k <= limit; k++) assertEquals(connected(m, k), masks(e, k), smiles + " " + k);
    }
    for (int mass : new int[] {2, 3}) {
      var m = withHydrogen(4, mass, Molecule.cHelperCIP);
      assertEquals(4, m.getBonds());
      e.set(m, 3);
      e.generateFragments();
      for (int k = 1; k <= 3; k++) assertEquals(connected(m, k), masks(e, k));
    }
    assertThrows(RuntimeException.class, () -> e.set(molecule("C".repeat(258)), 1));
  }

  @Test
  void seedAndSampleBounds() {
    assertAll(
        () -> {
          for (int level :
              new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
            var m = withHydrogen(4, 0, level);
            assertEquals(3, m.getBonds());
            assertEquals(4, m.getAllBonds());
            var e = new UniqueFragmentEstimator(1000);
            e.set(m, 2);
            e.generateFragments();
            assertEquals(connected(m, 1), masks(e, 1));
            assertEquals(PIN ? Set.of(3, 6, 9) : connected(m, 2), masks(e, 2));
          }
        },
        () -> {
          var m = withHydrogen(33, 0, Molecule.cHelperCIP);
          assertEquals(32, m.getBonds());
          var e = new UniqueFragmentEstimator(1000);
          e.set(m, 2);
          if (PIN) assertThrowsExactly(ArrayIndexOutOfBoundsException.class, e::generateFragments);
          else {
            e.generateFragments();
            assertEquals(32, e.get(1).size());
            assertEquals(31, e.get(2).size());
            for (var pair : e.get(2)) {
              assertEquals(2, pair.size());
              assertEquals(1, Math.abs(pair.get(0) - pair.get(1)));
              assertTrue(Math.max(pair.get(0), pair.get(1)) < 32);
            }
          }
        },
        () -> {
          var m = molecule("CCCCCC");
          var e = new UniqueFragmentEstimator(1000);
          e.set(m, 2);
          e.generateFragments();
          assertEquals(PIN ? Set.of(1, 2, 4) : connected(m, 1), masks(e, 1));
          assertEquals(PIN ? Set.of(3, 6, 12) : connected(m, 2), masks(e, 2));
        },
        () -> {
          var m = molecule("C1CCCCC1");
          var e = new UniqueFragmentEstimator(1000);
          e.set(m, 6);
          e.generateFragments();
          if (PIN) {
            assertEquals(Set.of(1, 2, 4, 8, 16, 32, 64), masks(e, 1));
            assertEquals(7, masks(e, 6).size());
          } else for (int k = 1; k <= 6; k++) assertEquals(connected(m, k), masks(e, k));
        },
        () -> {
          var m = molecule("C".repeat(19));
          var e = new UniqueFragmentEstimator(1000);
          e.set(m, 17);
          if (PIN) {
            var error = assertThrows(IndexOutOfBoundsException.class, e::generateFragments);
            assertTrue(error.getMessage().contains("10000"));
          } else {
            e.generateFragments();
            for (int k = 1; k <= 17; k++) {
              Set<Integer> windows = new HashSet<>();
              for (int start = 0; start <= 18 - k; start++) windows.add(((1 << k) - 1) << start);
              assertEquals(windows, masks(e, k));
            }
          }
        });
  }

  @Test
  void sampleRecords() {
    var empty = new ModelSampleFragments(3);
    assertEquals(0, empty.getUniqueFragments());
    assertEquals(0, empty.getUniqueFragmentsEstimated());
    var sample = new ModelSampleFragments(2, 17, 25);
    assertEquals(25, sample.getUniqueFragmentsEstimated());
    sample.setUniqueFragmentsEstimated(28);
    assertEquals(2, sample.getBondsFragment());
    assertEquals(17, sample.getUniqueFragments());
    assertEquals(28, sample.getUniqueFragmentsEstimated());
    assertEquals(
        "ModelSampleFragments{bondsFragment=2, uniqueFragments=17, uniqueFragmentsEstimated=28}",
        sample.toString());
    var cmp = ModelSampleFragments.getComparatorBonds();
    assertTrue(cmp.compare(empty, sample) > 0);
    assertTrue(cmp.compare(sample, empty) < 0);
    assertEquals(0, cmp.compare(sample, new ModelSampleFragments(2)));
  }
}
