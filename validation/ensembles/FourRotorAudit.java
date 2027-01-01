import java.io.BufferedOutputStream;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.HashSet;

/**
 * Recount FourRotorProbe rows using oriented plane normals, without any OCL dependencies. Each
 * output pair is the base-three torsion state (81 for exhaustion) and distance bit mask.
 */
public final class FourRotorAudit {
  private static final int BLOCKS = 16384;
  private static final int[] MODES = {2, 4};
  private static final String[] CHAINS = {"CCCCCCCl", "ClCCCCCC", "C(CCCCl)CC"};
  private static final int[][] PATHS = {
    {0, 1, 2, 3, 4, 5, 6}, {6, 5, 4, 3, 2, 1, 0}, {6, 5, 0, 1, 2, 3, 4}
  };

  private static void require(boolean condition, String reason) {
    if (!condition) throw new IllegalArgumentException(reason);
  }

  private record Point(double x, double y, double z) {
    Point {
      require(Double.isFinite(x) && Double.isFinite(y) && Double.isFinite(z), "nonfinite vector");
    }

    Point minus(Point b) {
      return new Point(x - b.x, y - b.y, z - b.z);
    }

    double dot(Point b) {
      return x * b.x + y * b.y + z * b.z;
    }

    Point cross(Point b) {
      return new Point(y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x);
    }

    double length() {
      return Math.sqrt(dot(this));
    }
  }

  private static int sector(Point a, Point b, Point c, Point d) {
    Point axis = c.minus(b);
    double length = axis.length();
    require(length > 1.1 && length < 1.8, "central bond length");
    // Both normals follow the directed chain. Their relative angle has the same
    // sign as the rotation of the two end substituents around b -> c.
    Point first = b.minus(a).cross(axis);
    Point second = axis.cross(d.minus(c));
    double scale = first.length() * second.length();
    require(Double.isFinite(scale) && scale > 0.25 * length * length, "degenerate planes");
    if (first.dot(second) < -0.5 * scale) return 0;
    return first.cross(second).dot(axis) > 0 ? 1 : 2;
  }

  private static String[] orders(int[] path) {
    int[] rank = new int[7];
    for (int i = 0; i < 7; i++) rank[path[i]] = i;
    String[] result = new String[21];
    int pos = 0;
    for (int i = 0; i < 7; i++)
      for (int j = i + 1; j < 7; j++) result[pos++] = Math.abs(rank[i] - rank[j]) == 1 ? "1" : "0";
    return result;
  }

  private static void pose(String[] fields, int[] path, String[] orders, BufferedOutputStream out)
      throws java.io.IOException {
    Point[] points = new Point[7];
    for (int i = 0; i < 7; i++) {
      int pos = 4 + 4 * path[i];
      require(fields[pos].equals(i == 6 ? "17" : "6"), "element");
      points[i] =
          new Point(
              Double.parseDouble(fields[pos + 1]),
              Double.parseDouble(fields[pos + 2]),
              Double.parseDouble(fields[pos + 3]));
    }
    for (int j = 0; j < orders.length; j++) require(fields[32 + j].equals(orders[j]), "bond order");

    int state = 0;
    for (int i = 0; i < 4; i++)
      state = 3 * state + sector(points[i], points[i + 1], points[i + 2], points[i + 3]);
    double distance = points[6].minus(points[0]).length();
    int mask = 0;
    for (int i = 0; i < 4; i++) if (distance < 4 + i) mask |= 1 << i;
    out.write(state);
    out.write(mask);
  }

  public static void main(String[] args) throws Exception {
    require(args.length <= 1, "usage: FourRotorAudit [blocks]");
    int blocks = args.length == 0 ? BLOCKS : Integer.parseInt(args[0]);
    require(blocks > 0 && blocks <= BLOCKS, "block count");
    var sha = MessageDigest.getInstance("SHA-256");
    var seen = new HashSet<Long>();
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out = new BufferedOutputStream(System.out);
    long row = 0;
    for (int index = 0; index < blocks; index++) {
      byte[] digest =
          sha.digest(("ocl-four-rotors-v1/" + index).getBytes(StandardCharsets.US_ASCII));
      long seed = 0;
      for (int k = 0; k < 6; k++) seed = seed * 256 + Byte.toUnsignedInt(digest[k]);
      require(seed != 0 && seen.add(seed), "seed schedule");
      String expected = Long.toString(seed);
      for (int mode : MODES) {
        for (int chain = 0; chain < CHAINS.length; chain++) {
          String[] bonds = orders(PATHS[chain]);
          boolean exhausted = false;
          for (int slot = 1; slot <= 82; slot++) {
            row++;
            try {
              String line = in.readLine();
              require(line != null, "truncated input");
              String[] fields = line.split(" ", -1);
              require(fields.length == 53 || fields.length == 5, "column count");
              require(
                  fields[0].equals(Integer.toString(mode))
                      && fields[1].equals(Integer.toString(slot))
                      && fields[2].equals(expected)
                      && fields[3].equals(CHAINS[chain]),
                  "schedule");
              if (fields.length == 5) {
                require(slot > 1 && fields[4].equals("exhausted"), "invalid exhaustion");
                exhausted = true;
                out.write(81);
                out.write(0);
              } else {
                require(!exhausted && slot < 82, "unexpected return");
                pose(fields, PATHS[chain], bonds, out);
              }
            } catch (IllegalArgumentException ex) {
              throw new IllegalArgumentException("row " + row + ": " + ex.getMessage(), ex);
            }
          }
        }
      }
    }
    require(in.readLine() == null, "extra input");
    out.flush();
    if (System.out.checkError()) throw new java.io.IOException("write failed");
  }
}
