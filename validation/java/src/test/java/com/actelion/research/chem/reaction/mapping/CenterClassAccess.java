package com.actelion.research.chem.reaction.mapping;

import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Test-only access to one class of atoms of the same element and mass. */
public final class CenterClassAccess {
  private CenterClassAccess() {}

  // The carbons are deliberately interleaved with seeded nitrogen atoms.
  private static StereoMolecule chain() {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 7; i++) {
      m.addAtom(i % 2 == 0 ? 6 : 7);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  // Enumerate edge subsets of a complete bipartite graph. Keep only maximal-size
  // matchings with distinct endpoints. No recursive permutation generator is used.
  private static Set<Integer> matchings(int n, int m) {
    Set<Integer> result = new HashSet<>();
    int target = Math.min(n, m);
    for (int mask = 1; mask < (1 << (n * m)); mask++) {
      if (Integer.bitCount(mask) != target) continue;
      int left = 0, right = 0;
      for (int edge = 0; edge < n * m; edge++) {
        if ((mask & (1 << edge)) == 0) continue;
        left |= 1 << (edge / m);
        right |= 1 << (edge % m);
      }
      if (Integer.bitCount(left) == target && Integer.bitCount(right) == target) result.add(mask);
    }
    return result;
  }

  public static void assignments(int n, int m) {
    int[] fixed = {0, 1, 0, 2, 0, 3, 0};
    int[] a = fixed.clone(), b = fixed.clone();
    var owner = new ReactionCenterMapper(chain(), chain(), a, b, 3, null);
    var group = owner.new UnmappedCenterAtoms();
    int[] left = {6, 0, 4, 2}, right = {2, 4, 6, 0};
    for (int r = 0; r < n; r++) group.addReactantAtom(left[r]);
    for (int p = 0; p < m; p++) group.addProductAtom(right[p]);
    int k = Math.min(n, m);
    assertEquals(k, group.getMappableAtomCount());
    assertFalse(group.mapObviousAtoms());
    Set<Integer> expected = matchings(n, m);
    assertEquals(expected.size(), group.getPermutationCount(), 0.0);
    int count = group.initializePermutations();
    assertEquals(expected.size(), count);
    int[] actual = {99, 1, 99, 3, 99, 5, 99};
    for (int index = 0; index < count; index++) {
      int[] l = new int[k + 2], r = new int[k + 4];
      Arrays.fill(l, -2);
      Arrays.fill(r, -2);
      group.getReactantAtoms(index, l, 1);
      group.getProductAtoms(index, r, 2);
      assertEquals(-2, l[0]);
      assertEquals(-2, l[k + 1]);
      for (int guard : new int[] {0, 1, k + 2, k + 3}) assertEquals(-2, r[guard]);
      int[] mapping = {99, 1, 99, 3, 99, 5, 99};
      for (int i = 0; i < n; i++) mapping[left[i]] = -1;
      for (int i = 0; i < k; i++) {
        assertEquals(-1, mapping[l[i + 1]]);
        mapping[l[i + 1]] = r[i + 2];
      }
      // Reuse the previous output to catch stale entries on the larger side.
      group.completeReactantToProductAtomMap(index, actual);
      assertArrayEquals(mapping, actual);
      int mask = 0;
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
          boolean paired = mapping[left[i]] == right[j];
          if (paired) mask |= 1 << (m * i + j);
          boolean[][] veto = new boolean[7][];
          veto[left[i]] = new boolean[7];
          veto[left[i]][right[j]] = true;
          assertEquals(paired, group.isVetoPermutation(index, veto));
        }
      }
      assertTrue(expected.remove(mask));
    }
    assertTrue(expected.isEmpty());
    assertArrayEquals(fixed, a);
    assertArrayEquals(fixed, b);
  }
}
