import java.io.*;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.Arrays;

/** Independent slot frequencies using the angle between oriented plane normals. */
public class ThreeRotorAudit {
  record Vector(double x, double y, double z) {
    Vector minus(Vector v) {
      return new Vector(x - v.x, y - v.y, z - v.z);
    }

    Vector cross(Vector v) {
      return new Vector(y * v.z - z * v.y, z * v.x - x * v.z, x * v.y - y * v.x);
    }

    double dot(Vector v) {
      return x * v.x + y * v.y + z * v.z;
    }
  }

  static int sector(Vector a, Vector b, Vector c, Vector d) {
    Vector axis = c.minus(b);
    Vector first = b.minus(a).cross(axis);
    Vector second = axis.cross(d.minus(c));
    double x = first.dot(second);
    double y = first.cross(second).dot(axis) / Math.sqrt(axis.dot(axis));
    double degrees = Math.toDegrees(Math.atan2(y, x));
    if (!Double.isFinite(degrees)
        || Math.abs(Math.abs(degrees) - 120) < 1e-10
        || Math.abs(degrees) < 1e-10) throw new IllegalArgumentException("boundary");
    if (Math.abs(degrees) > 120) return 0;
    return degrees > 0 ? 1 : 2;
  }

  public static void main(String[] args) throws Exception {
    var digest = MessageDigest.getInstance("SHA-256");
    int[][][][] n = new int[2][28][28][2];
    int[] mismatch = new int[2];
    try (var in = new BufferedReader(new InputStreamReader(System.in))) {
      for (int seed = 0; seed < 12288; seed++) {
        byte[] raw =
            digest.digest(("ocl-three-rotors-v1/" + seed).getBytes(StandardCharsets.US_ASCII));
        long expected = 0;
        for (int i = 0; i < 6; i++) expected = 256 * expected + Byte.toUnsignedInt(raw[i]);
        for (int mode = 0; mode < 2; mode++) {
          int[][] paths = new int[2][28];
          for (int order = 0; order < 2; order++) {
            for (int slot = 0; slot < 28; slot++) {
              String[] f = in.readLine().split(" ");
              if ((f.length != 43 && f.length != 5)
                  || Long.parseLong(f[2]) != expected
                  || !f[0].equals(mode == 0 ? "2" : "4")
                  || Integer.parseInt(f[1]) != slot + 1
                  || !f[3].equals(order == 0 ? "CCCCCCl" : "ClCCCCC"))
                throw new IOException("unexpected record order");
              int state = 27;
              if (f.length == 5) {
                if (slot == 0 || !f[4].equals("exhausted")) throw new IOException("bad exhaustion");
              } else {
                if (slot == 27 || (slot > 0 && paths[order][slot - 1] == 27))
                  throw new IOException("unexpected pose");
                Vector[] p = new Vector[6];
                for (int i = 0; i < 6; i++) {
                  int j = 5 + 4 * i;
                  p[order == 0 ? i : 5 - i] =
                      new Vector(
                          Double.parseDouble(f[j]),
                          Double.parseDouble(f[j + 1]),
                          Double.parseDouble(f[j + 2]));
                }
                state = 0;
                for (int j = 0; j < 3; j++)
                  state = state * 3 + sector(p[j], p[j + 1], p[j + 2], p[j + 3]);
              }
              n[mode][slot][state][order]++;
              paths[order][slot] = state;
            }
          }
          if (!Arrays.equals(paths[0], paths[1])) mismatch[mode]++;
        }
      }
      if (in.readLine() != null) throw new IOException("trailing frame");
    }
    System.out.println(mismatch[0] + " " + mismatch[1]);
    for (int[][][] mode : n)
      for (int[][] slot : mode) for (int[] row : slot) System.out.println(row[0] + " " + row[1]);
  }
}
