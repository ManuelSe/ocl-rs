import java.io.*;
import java.nio.charset.StandardCharsets;

/** Read the replay independently and emit the oriented-normal assignment for each slot. */
public class RotorPathAudit {
  public static void main(String[] args) throws IOException {
    try (var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
        var out = new BufferedOutputStream(System.out)) {
      String line;
      while ((line = in.readLine()) != null) {
        String[] f = line.split(" ");
        if (f.length == 5 && f[4].equals("exhausted")) {
          out.write(27);
          continue;
        }
        if (f.length != 43) throw new IOException("invalid row");
        var points = new ThreeRotorAudit.Vector[6];
        for (int i = 0; i < 6; i++) {
          int column = 5 + 4 * (f[3].equals("ClCCCCC") ? 5 - i : i);
          points[i] =
              new ThreeRotorAudit.Vector(
                  Double.parseDouble(f[column]),
                  Double.parseDouble(f[column + 1]),
                  Double.parseDouble(f[column + 2]));
        }
        int state = 0;
        for (int i = 0; i < 3; i++)
          state =
              3 * state
                  + ThreeRotorAudit.sector(points[i], points[i + 1], points[i + 2], points[i + 3]);
        out.write(state);
      }
    }
  }
}
