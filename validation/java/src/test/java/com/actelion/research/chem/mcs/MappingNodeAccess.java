package com.actelion.research.chem.mcs;

import static org.junit.jupiter.api.Assertions.*;

/** Test-only access to the walker's package-private processing nodes. */
public final class MappingNodeAccess {
  private MappingNodeAccess() {}

  private static void vacant(PossibleMappingsFrag2Mol node, int slot) {
    assertEquals(slot, node.getIndexProcessingArray());
    assertEquals(-1, node.getIndexAtomFrag());
    assertNull(node.getParent());
    assertEquals(0, node.getChilds());
    assertEquals(0, node.getRingClosures());
    assertTrue(node.empty());
    assertEquals("No parent, fragment atom -1, mapping mol atms .", node.toString());
  }

  public static void candidateOrder() {
    var root = new PossibleMappingsFrag2Mol(0, 3);
    var next = new PossibleMappingsFrag2Mol(1);
    vacant(root, 0);
    vacant(next, 1);
    root.setIndexAtomFrag(4);
    next.setIndexAtomFrag(0);
    root.addChild(next);
    root.addIndexMappingAtomMolecule(11);
    root.addIndexMappingAtomMolecule(7);
    root.addIndexMappingAtomMolecule(2);
    assertEquals("No parent, fragment atom 4, mapping mol atms 11,7,2.", root.toString());
    assertEquals(2, root.pollIndexMappingAtomMolecule());
    assertEquals("No parent, fragment atom 4, mapping mol atms 11,7.", root.toString());
    int[] candidates = {5, 0, 19, 13, 8, 3, 12, 9};
    for (int atom : candidates) next.addIndexMappingAtomMolecule(atom);
    assertEquals(
        "Parent 4, fragment atom 0, mapping mol atms 5,0,19,13,8,3,12,9.", next.toString());
    for (int i = candidates.length - 1; i >= 0; i--) {
      assertFalse(next.empty());
      assertEquals(candidates[i], next.pollIndexMappingAtomMolecule());
    }
    assertTrue(next.empty());
    assertEquals("Parent 4, fragment atom 0, mapping mol atms .", next.toString());
    assertEquals(7, root.pollIndexMappingAtomMolecule());
    assertEquals(11, root.pollIndexMappingAtomMolecule());
    assertTrue(root.empty());
  }

  public static void resetScope() {
    var root = new PossibleMappingsFrag2Mol(0, 8);
    var branch = new PossibleMappingsFrag2Mol(3);
    var first = new PossibleMappingsFrag2Mol(4);
    var second = new PossibleMappingsFrag2Mol(5);
    root.setIndexAtomFrag(3);
    branch.setIndexAtomFrag(5);
    first.setIndexAtomFrag(0);
    second.setIndexAtomFrag(2);
    root.addChild(branch);
    branch.addChild(first);
    branch.addChild(second);
    branch.addIndexCounterAtomFragmentRingClosure(4);
    branch.addIndexCounterAtomFragmentRingClosure(1);
    branch.addIndexMappingAtomMolecule(6);
    branch.addIndexMappingAtomMolecule(9);
    root.addIndexMappingAtomMolecule(7);
    branch.resetMappingMolecules();
    assertTrue(branch.empty());
    assertEquals(3, branch.getIndexProcessingArray());
    assertEquals(5, branch.getIndexAtomFrag());
    assertSame(root, branch.getParent());
    assertSame(branch, root.getChild(0));
    assertEquals(2, branch.getChilds());
    assertSame(first, branch.getChild(0));
    assertSame(second, branch.getChild(1));
    assertSame(branch, first.getParent());
    assertSame(branch, second.getParent());
    assertEquals(2, branch.getRingClosures());
    assertEquals(4, branch.getIndexCounterAtomFragmentRingClosure(0));
    assertEquals(1, branch.getIndexCounterAtomFragmentRingClosure(1));
    assertEquals(7, root.pollIndexMappingAtomMolecule());
    branch.addIndexMappingAtomMolecule(12);
    assertEquals("Parent 3, fragment atom 5, mapping mol atms 12.", branch.toString());
    // Each processing slot is reset individually before a new fragment.
    for (var node : new PossibleMappingsFrag2Mol[] {root, branch, first, second}) node.reset();
    vacant(root, 0);
    vacant(branch, 3);
    vacant(first, 4);
    vacant(second, 5);
    branch.addIndexCounterAtomFragmentRingClosure(2);
    assertEquals(1, branch.getRingClosures());
    assertEquals(2, branch.getIndexCounterAtomFragmentRingClosure(0));
  }
}
