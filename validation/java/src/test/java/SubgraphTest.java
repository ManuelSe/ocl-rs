import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.DescriptorWeightsHelper;
import com.actelion.research.chem.descriptor.flexophore.generator.MultCoordFragIndex;
import com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices;
import java.util.*;
import org.junit.jupiter.api.Test;

class SubgraphTest {
  private static final boolean PIN = true;

  private static SubGraphIndices fragment(int... atoms) {
    return new SubGraphIndices(atoms);
  }

  private static int[] sorted(int[] atoms) {
    Arrays.sort(atoms);
    return atoms;
  }

  @Test void membership() {
    SubGraphIndices f = new SubGraphIndices();
    f.addIndex(8);
    f.addIndex(new int[]{1, 3, 8});
    assertEquals(3, f.getNumIndices());
    assertTrue(f.contains(8));
    assertFalse(f.contains(2));
    assertEquals("1,3,8", f.toString());
    assertEquals(fragment(8, 3, 1), f);
    assertFalse(f.equals(null));
    assertFalse(f.equals("1,3,8"));
    assertNotEquals(fragment(8, 3, 2), f);
    assertNotEquals(fragment(8, 3), f);
    SubGraphIndices copy = new SubGraphIndices(f);
    Arrays.fill(copy.getAtomIndices(), 2);
    f.clear();
    assertEquals(0, f.getNumIndices());
    assertArrayEquals(new int[]{1,3,8}, sorted(copy.getAtomIndices()));
    assertTrue(copy.equalIndices(new int[]{8,1,3}));
    assertFalse(copy.equalIndices(new int[]{8,1}));
    assertFalse(copy.equalIndices(new int[]{8,1,2}));
  }

  @Test void duplicateIndex() {
    SubGraphIndices f = fragment(1, 2, 3);
    for (int i=1; i<=4; i++)
      for (int j=1; j<=4; j++)
        for (int k=1; k<=4; k++) {
          int[] a = {i,j,k};
          int[] before = a.clone();
          boolean match = PIN ? Math.max(i, Math.max(j,k)) <= 3
              : Arrays.equals(new int[]{1,2,3}, sorted(a.clone()));
          assertEquals(match, f.equalIndices(a));
          assertEquals(match, new MultCoordFragIndex(a).isEqualIndices(f));
          assertArrayEquals(before, a);
        }
  }

  @Test void hashLookup() throws Exception {
    // Detect inherited identity hashing without depending on a particular JVM's collisions.
    assertEquals(PIN ? Object.class : SubGraphIndices.class,
        SubGraphIndices.class.getMethod("hashCode").getDeclaringClass());
    if (!PIN) {
      for (int i=1; i<=32; i++) {
        SubGraphIndices a = fragment(i, 0), b = fragment(0, i);
        assertEquals(a.hashCode(), b.hashCode());
        assertTrue(new HashSet<>(List.of(a)).contains(b));
      }
    }
  }

  @Test void intersections() {
    for (int a=0; a<16; a++)
      for (int b=0; b<16; b++) {
        SubGraphIndices x = new SubGraphIndices(), y = new SubGraphIndices();
        for (int i=0; i<4; i++) {
          if ((a & (1<<i)) != 0) x.addIndex(i);
          if ((b & (1<<i)) != 0) y.addIndex(i);
        }
        assertEquals(a == b, x.equals(y));
        assertEquals((a & b)!=0, x.isOverlap(y));
        assertEquals(Integer.bitCount(a & b), x.getNumOverlappingIndices(y));
        assertEquals(Integer.compare(Integer.bitCount(a), Integer.bitCount(b)),
            SubGraphIndices.getComparatorNumIndices().compare(x,y));
        int[] merged = sorted(SubGraphIndices.getAtomIndices(List.of(x,y)));
        assertEquals(Integer.bitCount(a | b), merged.length);
        x.merge(y);
        assertArrayEquals(merged, sorted(x.getAtomIndices()));
        assertEquals(Integer.bitCount(b), y.getNumIndices());
      }
  }

  @Test void connectedSets() {
    List<SubGraphIndices> input = new ArrayList<>(List.of(
        fragment(0,1,2), fragment(3,4), fragment(1,2,3), fragment(7)));
    List<SubGraphIndices> pairs = SubGraphIndices.mergeOverlapping(input, 2);
    assertEquals(3, pairs.size());
    assertTrue(pairs.containsAll(List.of(fragment(0,1,2,3), fragment(3,4), fragment(7))));
    assertEquals(4, input.size());
    assertSame(input.get(0), pairs.get(0));
    assertEquals(4, input.get(0).getNumIndices());
    SubGraphIndices.merge(input);
    assertEquals(List.of(fragment(0,1,2,3,4),fragment(7)), input);
  }

  private static Molecule3D chain(int size, boolean reverse) {
    Molecule3D mol = new Molecule3D();
    for (int i=0; i<size; i++) mol.addAtom(6);
    for (int j=1; j<size; j++) {
      int i = reverse ? size-j : j;
      mol.addBond(i-1, i, Molecule3D.cBondTypeSingle);
    }
    mol.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    return mol;
  }

  @Test void singleAtomBridge() {
    checkTopology();
    for (int n=3; n<=10; n++)
      for (boolean reverse : new boolean[]{false,true}) {
        Molecule3D mol = chain(n, reverse);
        for (int mid=1; mid<n-1; mid++) {
          List<SubGraphIndices> groups = Arrays.asList(fragment(0), fragment(mid), fragment(n-1));
          if (reverse) Collections.reverse(groups);
          assertEquals(!PIN, SubGraphIndices.isLinker(mol, groups, 1));
          int[] expected = new int[n];
          Arrays.fill(expected, 1);
          expected[0] = expected[n-1] = 2;
          if (PIN) expected[mid] = 2;
          assertArrayEquals(expected, DescriptorWeightsHelper.calcCategory4Weights(groups, mol));
        }
      }
  }

  // Only unselected vertices may occur inside a path to a neighbouring group.
  private static void checkTopology() {
    int checks = 0;
    for (int mask=0; mask<1024; mask++) {
      Molecule3D mol = new Molecule3D();
      for (int i=0; i<5; i++) mol.addAtom(6);
      int[] edges = new int[5];
      int bit = 1;
      for (int i=0; i<5; i++)
        for (int j=0; j<i; j++, bit*=2)
          if ((mask & bit) != 0) {
            mol.addBond(i, j, Molecule3D.cBondTypeSingle);
            edges[i] |= 1<<j;
            edges[j] |= 1<<i;
          }
      mol.ensureHelperArrays(Molecule3D.cHelperNeighbours);
      for (int selected=1; selected<32; selected++) {
        List<SubGraphIndices> groups = new ArrayList<>();
        int[] reach = edges.clone();
        for (int k=0; k<5; k++) {
          if ((selected & (1<<k)) != 0) {
            groups.add(fragment(k));
          } else {
            for (int i=0; i<5; i++)
              if ((reach[i] & (1<<k)) != 0) reach[i] |= reach[k];
          }
        }
        for (int j=0; j<groups.size(); j++) {
          int i = groups.get(j).getAtomIndices()[0];
          boolean expected = Integer.bitCount(reach[i] & selected & ~(1<<i)) >= 2;
          boolean actual = SubGraphIndices.isLinker(mol, groups, j);
          // The pinned search exits at its first hit for every singleton.
          if (actual != (!PIN && expected))
            fail("edges=" + mask + " selected=" + selected + " atom=" + i);
          checks++;
        }
      }
    }
    assertEquals(81920, checks);
  }

  @Test void endpoints() {
    Molecule3D mol = chain(6, false);
    List<SubGraphIndices> groups = List.of(fragment(0),fragment(2,3),fragment(5));
    assertTrue(SubGraphIndices.isLinker(mol, groups, 1));
    assertFalse(SubGraphIndices.isLinker(mol, groups, 0));
    assertFalse(SubGraphIndices.isLinker(mol, groups, 2));
    assertFalse(SubGraphIndices.isLinker(mol, List.of(fragment(0,5),fragment(2,3)), 1));
    assertArrayEquals(new int[]{2,1,1,1,1,2}, DescriptorWeightsHelper.calcCategory4Weights(groups, mol));
    mol.setAtomicNo(2, 7);
    mol.setAtomCharge(2, 1);
    mol.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    assertFalse(SubGraphIndices.isOnlyCarbon(mol, groups.get(1)));
    assertTrue(SubGraphIndices.isCharged(mol, groups.get(1)));
    assertArrayEquals(new int[]{2,1,2,2,1,2}, DescriptorWeightsHelper.calcCategory4Weights(groups, mol));
    mol.setAtomCharge(3, -1);
    assertFalse(SubGraphIndices.isCharged(mol, groups.get(1)));
  }
}
