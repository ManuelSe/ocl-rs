package com.actelion.research.chem.optimization;

public final class LineSweep implements Evaluable {
  final double start, offset, stiffness, sign;
  double x, best, first, next;
  int moves;

  LineSweep(double start, double offset, double stiffness, double sign) {
    this.x = this.start = start;
    this.offset = offset;
    this.stiffness = stiffness;
    this.sign = sign;
    best = value(x);
  }

  double gap(double p) {
    return (p - start) - sign * offset;
  }

  double value(double p) {
    double z = gap(p);
    return .5 * stiffness * z * z;
  }

  public double[] getState() {
    return new double[] {x};
  }

  public void setState(double[] state) {
    x = state[0];
    if (++moves == 1) first = x;
    if (moves == 2) next = x;
  }

  public double getFGValue(double[] gradient) {
    gradient[0] = stiffness * gap(x);
    best = Math.min(best, value(x));
    return value(x);
  }

  public static void main(String[] args) {
    for (double k :
        new double[] {
          .125, .5, 1, 1.5, 1.875, 1.9, 1.92, 1.9375, 1.96875, 1.99, 2, 2.25, 3, 5, 8, 16, 64, 256
        })
      for (double start : new double[] {0, 1, -2})
        for (double sign : new double[] {-1, 1})
          for (int i = 1; i <= 256; i++) {
            double offset = i / 2048.;
            LineSweep s = new LineSweep(start, offset, k, sign);
            double[] gradient = {0};
            double initial = s.getFGValue(gradient);
            double[] dir = {-gradient[0]};
            Object[] r =
                Lnsrch.minimizeEnergyAroundDirection(
                    s, initial, gradient, dir, .25 * Math.abs(gradient[0]));
            if (r[1] != gradient || (double) r[0] != s.value(s.x) || gradient[0] != k * s.gap(s.x))
              throw new AssertionError();
            LineSweep full = new LineSweep(start, offset, k, sign);
            double y = new OptimizerLBFGS(20, 1e-8).optimize(full)[0];
            if (y != full.x || !Double.isFinite(y)) throw new AssertionError();
            System.out.println(
                k
                    + " "
                    + start
                    + " "
                    + sign
                    + " "
                    + i
                    + " "
                    + s.first
                    + " "
                    + s.next
                    + " "
                    + s.moves
                    + " "
                    + r[2]
                    + " "
                    + s.x
                    + " "
                    + s.best
                    + " "
                    + y
                    + " "
                    + full.moves);
          }
  }
}
