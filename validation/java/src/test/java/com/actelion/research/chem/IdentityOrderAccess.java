package com.actelion.research.chem;

import java.util.Arrays;

// Exercise the internal records in isolation. Current canonicalization may bypass them.
public final class IdentityOrderAccess {
  private IdentityOrderAccess() {}

  public static int[] remaining(int[] options) {
    var cursor = new MesoFragmentBranch(options, 2, 4);
    int[] result = new int[options.length + 2];
    int n = 0;
    while (cursor.hasNextMirrorAtom()) {
      if (!cursor.hasNextMirrorAtom() || n >= options.length) throw new AssertionError();
      result[n++] = cursor.getNextMirrorAtom();
    }
    result[n++] = cursor.getNextMirrorAtom();
    result[n++] = cursor.getNextMirrorAtom();
    if (cursor.hasNextMirrorAtom()) throw new AssertionError();
    return Arrays.copyOf(result, n);
  }

  public static int compare(int[] a, int[] b) {
    var first = new CanonizerParity(a[0], a[1], a[2], a[3]);
    var second = new CanonizerParity(b[0], b[1], b[2], b[3]);
    return first.compareTo(second);
  }

  public static int compare(Canonizer c, int[] a, int[] b) {
    var left = c.new ESRGroup(Molecule.cESRTypeAnd, 0);
    var right = c.new ESRGroup(Molecule.cESRTypeAnd, 1);
    left.rankList = a.clone();
    right.rankList = b.clone();
    return left.compareTo(right);
  }
}
