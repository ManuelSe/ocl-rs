import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.Random;

/** Post-hoc draw model for the two specified chains, with no OCL classes on the path. */
public class TorsionDrawAudit {
  enum Variant { STANDARD, UNIFORM, FIXED_WEIGHTS, NO_FRAGMENT_DRAWS, NO_CHLORINE, REVERSED_SIGN }

  record Peak(int side, int centre) {
    static Peak read(int line, String expectedId, String angles) throws Exception {
      Path folder = Path.of("upstream/openchemlib/src/main/resources/resources/cod");
      String id = Files.readAllLines(folder.resolve("torsionID.txt")).get(line - 1);
      String angle = Files.readAllLines(folder.resolve("torsionAngle.txt")).get(line - 1);
      if (!expectedId.equals(id) || !angles.equals(angle)) throw new AssertionError("row " + line);
      String[] weights = Files.readAllLines(folder.resolve("torsionFrequency.txt"))
          .get(line - 1).split(",", -1);
      if (weights.length != 2) throw new AssertionError("weight count");
      return new Peak(Integer.parseInt(weights[0]), Integer.parseInt(weights[1]));
    }

    int draw(Random rng, boolean weighted, int attempt, Variant v) {
      int index;
      if (weighted) {
        // The off-axis angle and its reflection have equal probability.
        double mix = switch (v) {
          case UNIFORM -> 1;
          case FIXED_WEIGHTS -> 0;
          default -> attempt / 64.0;
        };
        double wing = (1 - mix) * side / (centre + 2 * side) + mix / 3;
        double u = rng.nextDouble();
        index = u <= wing ? 0 : u <= 1 - wing ? 1 : 2;
      } else {
        index = rng.nextInt(3);
      }
      // A positive recorded torsion is negative in the archive's projected convention.
      return v == Variant.REVERSED_SIGN ? (4 - index) % 3 : (index + 2) % 3;
    }
  }

  static String predict(long seed, boolean weighted, Peak first, Peak last, Variant v) {
    var rng = new Random(seed);
    var states = new StringBuilder();
    if (weighted) states.append('0');
    while (states.length() < 9) {
      int before = states.length();
      for (int attempt = 1; attempt <= 64; attempt++) {
        if (v != Variant.NO_FRAGMENT_DRAWS) {
          for (int j = 0; j < 3; j++) {
            if (weighted) rng.nextDouble();
            else rng.nextInt(1);
          }
        }
        int a = first.draw(rng, weighted, attempt, v);
        int b = last.draw(rng, weighted, attempt, v);
        int state = 3 * a + b;
        if (states.indexOf(Integer.toString(state)) >= 0) continue;
        states.append(state);
        break;
      }
      if (states.length() == before) break;
    }
    return states + "9".repeat(10 - states.length());
  }

  public static void main(String[] args) throws Exception {
    var carbon = Peak.read(228, "gC`@Dij@zHXis]HNB", "68,180");
    var chlorine = Peak.read(325, "gC`HADIKTAuhis^XH", "65,180");
    if (!carbon.equals(new Peak(9,91)) || !chlorine.equals(new Peak(45,55)))
      throw new AssertionError("COD frequencies");
    var sha = MessageDigest.getInstance("SHA-256");
    int[] different = new int[Variant.values().length];
    int count = 0;
    for (String row : Files.readAllLines(Path.of("reports/return-depth.txt"))) {
      String key = "ocl-return-depth-v1/" + count++;
      byte[] bytes = sha.digest(key.getBytes(StandardCharsets.US_ASCII));
      long seed = 0;
      for (int i = 0; i < 6; i++) seed = (seed << 8) | (bytes[i] & 255);
      String prefix = seed + " ";
      if (!row.startsWith(prefix) || row.length() != prefix.length() + 80)
        throw new AssertionError("record " + count);
      for (int j = 0; j < 8; j++) {
        int pos = prefix.length() + 10 * j;
        for (Variant v : Variant.values()) {
          boolean useCl = j % 4 >= 2 && v != Variant.NO_CHLORINE;
          String pred = predict(seed, j >= 4, carbon, useCl ? chlorine : carbon, v);
          if (!row.startsWith(pred, pos)) {
            if (v == Variant.STANDARD) throw new AssertionError("row " + count + " stream " + j);
            different[v.ordinal()]++;
          }
        }
      }
    }
    if (count != 12288) throw new AssertionError("incomplete schedule");
    for (Variant v : Variant.values()) {
      if (v != Variant.STANDARD && different[v.ordinal()] == 0)
        throw new AssertionError("undetected change " + v);
      System.out.println(v + " differing streams " + different[v.ordinal()]);
    }
  }
}
