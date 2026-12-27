import java.io.*;
import java.util.*;

public class UniformStop {
  static int returns(long seed, int limit) {
    var rng = new Random(seed);
    boolean[] seen = new boolean[9];
    for (int n = 0; n < 9; n++) {
      boolean added = false;
      for (int i = 0; i < limit; i++) {
        // Each single-conformation rigid fragment consumes one draw.
        for (int j = 0; j < 3; j++) rng.nextInt(1);
        int state = 3 * rng.nextInt(3) + rng.nextInt(3);
        if (seen[state]) continue;
        seen[state] = true;
        added = true;
        break;
      }
      if (!added) return n;
    }
    return 9;
  }

  public static void main(String[] args) throws IOException {
    var input = new BufferedReader(new InputStreamReader(System.in));
    int n = 0, shortStreams = 0;
    int[] errors = new int[3];
    for (String line; (line = input.readLine()) != null; ) {
      String[] row = line.split(" ");
      long seed = Long.parseLong(row[0]);
      int expected = returns(seed, 64);
      if (expected < 9) shortStreams++;
      for (int j = 0; j < 4; j++) {
        int count = row[1].substring(j * 10, j * 10 + 10).indexOf('9');
        if (expected != count) errors[1]++;
      }
      if (returns(seed, 63) != expected) errors[0]++;
      if (returns(seed, 65) != expected) errors[2]++;
      n++;
    }
    System.out.println(n+" "+shortStreams+" "+Arrays.toString(errors));
  }
}
