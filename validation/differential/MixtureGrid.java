import java.util.Arrays;
import smile.stat.distribution.GaussianDistribution;
import smile.stat.distribution.Mixture;

/** Independent integer calculations for the component selector. Run in a fresh JVM. */
public class MixtureGrid {
  private static final int GRID = 1 << 24;
  private static final int COUNT = 131072;
  private static final int SEED = 2477;
  private static int calls;

  private static Mixture.Component point(final int tag) {
    return new Mixture.Component(0, new GaussianDistribution(tag, 0) {
      @Override public double rand() { calls++; return tag; }
    });
  }

  // For this seed the two initialization words are 0 and 2477.
  private static int[] ticks() {
    int i = 2, j = 2, k = 1 + SEED/169, h = SEED%169;
    int[] ring = new int[97];
    for (int slot = 0; slot < 97; slot++) {
      for (int bit = 0; bit < 24; bit++) {
        int value = i*j*k % 179;
        i = j;
        j = k;
        k = value;
        h = (53*h + 1) % 169;
        ring[slot] = 2*ring[slot] + ((h*k >>> 5) & 1);
      }
    }
    int[] ticks = new int[COUNT + 1];
    for (int n = 1; n <= ticks.length; n++) {
      int slot = Math.floorMod(-n, 97);
      int other = Math.floorMod(33-n, 97);
      ring[slot] = Math.floorMod(ring[slot] - ring[other], GRID);
      long carry = Math.floorMod(362436L - n*7654321L, (long) GRID - 3);
      ticks[n-1] = Math.floorMod(ring[slot] - (int)carry, GRID);
    }
    return ticks;
  }

  public static void main(String[] args) {
    if (args.length != 1 || !(args[0].equals("original") || args[0].equals("corrected")))
      throw new IllegalArgumentException("Choose original or corrected");
    boolean corrected = args[0].equals("corrected");
    int[] ticks = ticks();
    smile.math.Math.setSeed(SEED);
    for (int i = 0; i <= COUNT; i++)
      if (smile.math.Math.random()*GRID != ticks[i]) throw new AssertionError("tick " + i);
    if (ticks[9335] != 0 || ticks[0] != 9141832) throw new AssertionError("fixture");

    int boundary = 0, impossible = 0;
    for (int shift = -1; shift <= 1; shift++) {
      smile.math.Math.setSeed(SEED);
      for (int i = 0; i < COUNT; i++) {
        int cut = Math.max(0, Math.min(GRID, ticks[i]+shift));
        Mixture.Component a = point(7), b = point(13), c = point(42);
        a.priori = (double)cut / GRID;
        c.priori = 1 - a.priori;
        double actual = new Mixture(Arrays.asList(a, b, c)).rand();
        if (cut == ticks[i]) boundary++;
        if (actual == 13 || (actual == 7 && cut == 0) || (actual == 42 && cut == GRID))
          impossible++;
        boolean first = ticks[i] < cut || (!corrected && ticks[i] == cut);
        if (actual != (first ? 7 : 42)) throw new AssertionError("choice " + i);
      }
      if (smile.math.Math.random()*GRID != ticks[COUNT]) throw new AssertionError("draw count");
    }
    if (calls != 3*COUNT || boundary != 131073 || impossible != (corrected ? 0 : 2))
      throw new AssertionError("totals");
    System.out.println(calls + " selections, " + boundary + " ties, " + impossible + " zero-weight selections");
  }
}
