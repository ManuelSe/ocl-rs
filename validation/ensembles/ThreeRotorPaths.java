import java.io.*;
import java.util.*;

/** Cross-check the paired counts with plane normals and dense sector tables. */
class ThreeRotorPaths {
  static class Stream {
    int length;
    int[] state = new int[27];
    double[] span = new double[27];
    boolean[] visited = new boolean[27];

    Stream(BufferedReader in, int mode, int order, long seed) throws IOException {
      boolean stopped = false;
      for (int i = 0; i < 28; i++) {
        String[] f = in.readLine().split(" ");
        if (Integer.parseInt(f[0]) != mode || Integer.parseInt(f[1]) != i + 1
            || Long.parseLong(f[2]) != seed || !f[3].equals(order == 0 ? "CCCCCCl" : "ClCCCCC"))
          throw new IOException("bad sequence");
        if (f.length == 5 && f[4].equals("exhausted")) {
          stopped = true;
          continue;
        }
        if (stopped || f.length != 43 || i == 27) throw new IOException("invalid pose");
        var p = new ThreeRotorAudit.Vector[6];
        for (int atom = 0; atom < 6; atom++) {
          int j = 4 * (order == 0 ? atom : 5 - atom) + 4;
          if (Integer.parseInt(f[j]) != (atom == 5 ? 17 : 6)) throw new IOException("mapping");
          p[atom] = new ThreeRotorAudit.Vector(
              Double.parseDouble(f[j + 1]), Double.parseDouble(f[j + 2]), Double.parseDouble(f[j + 3]));
        }
        int code = 0;
        for (int j = 0; j < 3; j++)
          code = code * 3 + ThreeRotorAudit.sector(p[j], p[j + 1], p[j + 2], p[j + 3]);
        if (visited[code]) throw new IOException("repeated state");
        visited[code] = true;
        state[length++] = code;
        var delta = p[5].minus(p[0]);
        span[code] = Math.sqrt(delta.dot(delta));
        if (!Double.isFinite(span[code])) throw new IOException("nonfinite distance");
      }
      if (!stopped || length == 0) throw new IOException("bad exhaustion");
    }
  }

  static class Counts {
    int changed, lengths, shared, only, same, both, one, over5, over10;
    double peak;
    int[] prefixes = new int[28];

    void add(Stream a, Stream b) {
      if (!Arrays.equals(a.visited, b.visited)) changed++;
      if (a.length != b.length) lengths++;
      int size = Math.min(a.length, b.length);
      one += Math.abs(a.length - b.length);
      both += size;
      int prefix = 0;
      for (int i = 0; i < size; i++) {
        if (a.state[i] == b.state[i]) {
          same++;
          if (prefix == i) prefix++;
        }
      }
      prefixes[prefix]++;
      if (prefix == size && a.length == b.length) throw new IllegalArgumentException("identical");
      for (int i = 0; i < 27; i++) {
        if (a.visited[i] != b.visited[i]) only++;
        if (a.visited[i] && b.visited[i]) {
          shared++;
          double d = Math.abs(a.span[i] - b.span[i]);
          if (d > .05) over5++;
          if (d > .10) over10++;
          peak = Math.max(peak, d);
        }
      }
    }

    void report() {
      System.out.printf(Locale.ROOT, "%d %d %d %d %d %d %d %d %d %.17g%n",
          changed, lengths, shared, only, same, both, one, over5, over10, peak);
      System.out.println(Arrays.toString(prefixes));
    }
  }

  public static void main(String[] args) throws Exception {
    Counts[] counts = {new Counts(), new Counts()};
    int[] large = new int[28];
    try (var in = new BufferedReader(new InputStreamReader(System.in));
         var seeds = new BufferedReader(new FileReader(args[0]))) {
      for (int i = 0; i < 12288; i++) {
        long seed = Long.parseLong(seeds.readLine());
        boolean found = false;
        double[] left = new double[27], right = new double[27];
        for (int mode : new int[] {2, 4}) {
          Stream a = new Stream(in, mode, 0, seed);
          Stream b = new Stream(in, mode, 1, seed);
          counts[mode / 2 - 1].add(a, b);
          for (int j = 0; j < 27; j++) {
            boolean hit = a.visited[j] && b.visited[j] && Math.abs(a.span[j] - b.span[j]) > .05;
            if (mode == 2 && hit) {
              found = true;
              large[j + 1]++;
              left[j] = a.span[j];
              right[j] = b.span[j];
            } else if (mode == 4 && (hit != (left[j] != right[j])
                || hit && (a.span[j] != left[j] || b.span[j] != right[j]))) {
              throw new IOException("strategy mismatch");
            }
          }
        }
        if (found) large[0]++;
      }
      if (in.readLine() != null || seeds.readLine() != null) throw new IOException("extra data");
    }
    for (Counts c : counts) c.report();
    System.out.println(Arrays.toString(large));
  }
}
