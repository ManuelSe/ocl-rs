import com.actelion.research.util.EncoderFloatingPointNumbers;
import com.actelion.research.util.EncoderIntegerNumbers;
import java.io.*;
import java.util.*;

public class NumberGrid {
  static String doubles(double[] data) {
    StringJoiner codes = new StringJoiner(",");
    for (double v : data) codes.add(Long.toHexString(Double.doubleToRawLongBits(v)));
    return codes.toString();
  }

  static String ints(int[] data) {
    StringJoiner codes = new StringJoiner(",");
    for (int v : data) codes.add(Integer.toString(v));
    return codes.toString();
  }

  static void record(String kind, int bits, String values, String encoded) {
    String decoded =
        encoded.startsWith("ERROR")
            ? "-"
            : kind.equals("I")
                ? ints(EncoderIntegerNumbers.decode(encoded))
                : doubles(EncoderFloatingPointNumbers.decode(encoded));
    System.out.println(kind + "\t" + bits + "\t" + values + "\t" + encoded + "\t" + decoded);
  }

  public static void main(String[] args) throws Exception {
    if (args.length > 0) {
      try (BufferedReader r = new BufferedReader(new FileReader(args[0]))) {
        String line;
        while ((line = r.readLine()) != null) {
          String[] row = line.split("\t");
          record(row[0], Integer.parseInt(row[1]), row[2], row[3]);
        }
      }
      return;
    }
    Random bounds = new Random(2041);
    for (int k = 0; k < 256; k++) {
      int low = k == 0 ? Integer.MIN_VALUE : k == 1 ? -1 : bounds.nextInt() | Integer.MIN_VALUE;
      int high = k < 128 ? low - Integer.MIN_VALUE : Integer.MAX_VALUE;
      int[] values = {low, high, low + 1, high - 1, 0, low, high};
      String encoded;
      try {
        encoded = EncoderIntegerNumbers.encode(values);
      } catch (IllegalArgumentException ex) {
        encoded = "ERROR:" + ex.getClass().getSimpleName();
      }
      record("I", 32, ints(values), encoded);
    }
    Random rng = new Random(34491);
    for (int width = 1; width <= 32; width++)
      for (int low : new int[] {Integer.MIN_VALUE, -1000000, -1, 0, 1000000})
        for (int n : new int[] {2, 9, 129, 3301}) {
          long span = (1L << width) - 1;
          if (low + span > Integer.MAX_VALUE) continue;
          int[] data = new int[n];
          for (int j = 0; j < n; j++) data[j] = (int) (low + (rng.nextLong() & span));
          data[0] = low;
          data[n - 1] = (int) (low + span);
          int[] copy = data.clone();
          String encoded;
          try {
            encoded = EncoderIntegerNumbers.encode(data);
          } catch (IllegalArgumentException ex) {
            encoded = "ERROR:" + ex.getClass().getSimpleName();
          }
          if (!Arrays.equals(copy, data)) throw new AssertionError();
          record("I", width, ints(data), encoded);
        }
    for (int bits = 1; bits <= 64; bits++)
      for (double[] limits :
          new double[][] {
            {0, 1},
            {-7, 11},
            {-12, -1},
            {.5, .5},
            {1e12, 1e12 + 1},
            {-1e12, -1e12 + 1},
            {1, Math.nextUp(1.0)},
            {-1, Math.nextUp(-1.0)},
            {0, Double.MIN_NORMAL},
            {-1e250, 1e250},
            {-1e-110, 1e-110},
            {1e21, Math.nextUp(1e21)}
          })
        for (int n : new int[] {2, 17, 155}) {
          double[] data = new double[n];
          for (int j = 0; j < n; j++)
            data[j] = limits[0] + (limits[1] - limits[0]) * rng.nextDouble();
          data[0] = limits[0];
          data[n - 1] = limits[1];
          double[] copy = data.clone();
          String encoded = EncoderFloatingPointNumbers.encode(data, bits);
          if (!Arrays.equals(copy, data)) throw new AssertionError();
          record("D", bits, doubles(data), encoded);
          if (Math.abs(limits[0]) >= 1e-20 && Math.abs(limits[1]) <= 1e15) {
            float[] f = new float[n];
            for (int j = 0; j < n; j++) copy[j] = f[j] = (float) data[j];
            float[] original = f.clone();
            encoded = EncoderFloatingPointNumbers.encode(f, bits);
            if (!Arrays.equals(original, f)) throw new AssertionError();
            record("F", bits, doubles(copy), encoded);
          }
        }
  }
}
