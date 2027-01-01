package com.actelion.research.chem.reaction.mapping;

import com.actelion.research.chem.StereoMolecule;

public final class IncomingAccess {
  private IncomingAccess() {}

  public static int compare(int a, int b, int c, int d) {
    return new RootAtomPair(a, b).compareTo(new RootAtomPair(c, d));
  }

  public static boolean[] copy(
      StereoMolecule product,
      int start,
      StereoMolecule target,
      int[] match,
      int[] remap,
      int[] mapNoToAtom) {
    boolean[] used = new boolean[product.getAtoms()];
    var fragment = new RuleIncomingFragment(product, start, used);
    fragment.apply(target, match, remap, mapNoToAtom);
    return used;
  }
}
