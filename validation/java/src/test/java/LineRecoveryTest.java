import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.optimization.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class LineRecoveryTest {
  private static final boolean PIN = true;

  private static class Dyadic implements Evaluable {
    final double origin, target, k;
    final int dim;
    double[] state;
    final List<Double> probes = new ArrayList<>();

    Dyadic(int dim, int curvature, int signedDistance, int start) {
      this.dim = dim;
      this.k = curvature / 128.;
      origin = start;
      target = start + signedDistance / 4096.;
      state = new double[dim];
      Arrays.fill(state, origin);
    }

    public double[] getState() {
      return state.clone();
    }

    public void setState(double[] next) {
      state = next.clone();
      probes.add(state[dim - 1]);
    }

    public double getFGValue(double[] g) {
      double energy = 0;
      for (int i = 0; i < dim; i++) {
        double d = state[i] - (i == dim - 1 ? target : origin);
        g[i] = k * d;
        energy += .5 * k * d * d;
      }
      return energy;
    }
  }

  @Test
  void reverse() {
    for (int dim : new int[] {1, 3})
      for (int k : new int[] {244, 248, 254, 255})
        for (int o : new int[] {-2, 0, 3})
          for (int d : new int[] {-120, -47, -11, 11, 47, 120})
            for (int budget : new int[] {1, 200}) {
              Dyadic q = new Dyadic(dim, k, d, o);
              double[] r = new OptimizerLBFGS(budget, 1e-7).optimize(q);
              double step = k * d / 524288.;
              assertArrayEquals(q.state, r);
              assertEquals(o + step, q.probes.get(0));
              assertEquals(o + ((PIN ? 0 : step) - step / 10), q.probes.get(1));
              if (budget == 1) assertEquals(PIN ? 3 : 2, q.probes.size());
              if (PIN) assertEquals(o, r[dim - 1]);
              else if (budget == 200)
                assertEquals(q.target, r[dim - 1], 1e-7 * Math.sqrt(dim) / q.k);
            }
  }

  @Test
  void acceptedOrRejected() {
    for (int k : new int[] {128, 192, 224, 240, 243, 256, 264})
      for (int d : new int[] {-120, 120}) {
        Dyadic q = new Dyadic(1, k, d, 0);
        double[] result = new OptimizerLBFGS(1, .001).optimize(q);
        double step = k * d / 524288.;
        assertEquals(step, q.probes.get(0));
        assertEquals(k >= 256 ? 2 : 1, q.probes.size());
        assertEquals(k >= 256 ? step / 10 : step, result[0]);
      }
  }
}
