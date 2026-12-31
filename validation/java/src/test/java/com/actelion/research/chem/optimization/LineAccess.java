package com.actelion.research.chem.optimization;

// Keep access to the package-private routine in the test tree.
public final class LineAccess {
  private LineAccess() {}

  public static Object[] search(
      Evaluable f, double initial, double[] gradient, double[] direction, double move) {
    return Lnsrch.minimizeEnergyAroundDirection(f, initial, gradient, direction, move);
  }
}
