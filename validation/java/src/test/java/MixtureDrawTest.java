import static org.junit.jupiter.api.Assertions.*;
import java.util.List;
import java.util.concurrent.FutureTask;
import org.junit.jupiter.api.Test;
import smile.stat.distribution.GaussianDistribution;
import smile.stat.distribution.Mixture;

class MixtureDrawTest {
  private static final boolean PIN = true;
  private static final int GRID = 1 << 24;

  // Only the selector advances the stream. The components are point masses.
  private static Mixture.Component point(double weight, int label) {
    return new Mixture.Component(weight, new GaussianDistribution(label, 0) {
      @Override public double rand() { return label; }
    });
  }

  private static double[] draw(int skip, double cut) throws Exception {
    var result = new FutureTask<double[]>(() -> {
      var mix = new Mixture(List.of(point(cut, 7), point(0, 13), point(1-cut, 42)));
      smile.math.Math.setSeed(2477);
      for (int i = 0; i < skip; i++) smile.math.Math.random();
      double before = smile.math.Math.random();
      smile.math.Math.setSeed(2477);
      for (int i = 0; i < skip; i++) smile.math.Math.random();
      return new double[]{before * GRID, mix.rand(), smile.math.Math.random() * GRID};
    });
    new Thread(result).start();
    return result.get();
  }

  @Test void zeroMass() throws Exception {
    double[] atZero = draw(9335, 0);
    assertEquals(0, atZero[0]);
    assertEquals(11020384, atZero[2]);
    assertEquals(PIN ? 7 : 42, atZero[1]);
    double[] interior = draw(0, 9141832.0 / GRID);
    assertEquals(9141832, interior[0]);
    assertEquals(PIN ? 7 : 42, interior[1]);
  }

  @Test void eitherSide() throws Exception {
    assertArrayEquals(new double[]{9141832, 7, 1307035}, draw(0, 9141833.0 / GRID));
    assertArrayEquals(new double[]{9141832, 42, 1307035}, draw(0, 9141831.0 / GRID));
    assertArrayEquals(new double[]{0, 7, 11020384}, draw(9335, 1.0 / GRID));
    assertArrayEquals(new double[]{0, 7, 11020384}, draw(9335, 1));
    assertArrayEquals(new double[]{14957486, 42, 0}, draw(9334, .5));
  }
}
