import com.actelion.research.chem.conf.TorsionDB;
import java.nio.file.*;
import java.util.*;

public class TorsionBins {
  static byte[] expand(String row) {
    String[] cells = row.split(",", -1);
    int width = cells.length;
    if (width != 19 && width != 36 && width != 37 && width != 72) throw new AssertionError(width);
    byte[] data = new byte[72];
    for (int slot = 0; slot < 72; slot++) {
      int j = width <= 36 ? slot % 36 : slot;
      if (width == 19) j = Math.min(j, 36 - j);
      if (width == 37) j = Math.min(j, 72 - j);
      data[slot] = Byte.parseByte(cells[j]);
    }
    return data;
  }

  public static void main(String[] args) throws Exception {
    var dir = Path.of(args[0]);
    var ids = Files.readAllLines(dir.resolve("torsionID.txt"));
    var rows = Files.readAllLines(dir.resolve("torsionBins.txt"));
    var keys = new HashSet<>(ids);
    if (keys.size() != 7382 || ids.size() != keys.size() || rows.size() != ids.size())
      throw new AssertionError();
    switch (args[1]) {
      case "bins" -> TorsionDB.initialize(TorsionDB.MODE_BINS);
      case "both" -> TorsionDB.initialize(TorsionDB.MODE_BINS | TorsionDB.MODE_ANGLES, 0);
      case "staged" -> {
        TorsionDB.initialize(TorsionDB.MODE_ANGLES);
        TorsionDB.initialize(TorsionDB.MODE_BINS);
      }
      default -> throw new IllegalArgumentException(args[1]);
    }
    int[] total = new int[2],
        failed = new int[2],
        different = new int[2],
        reverseFailures = new int[2];
    for (int j = 0; j < ids.size(); j++) {
      String key = ids.get(j);
      byte[] stored = expand(rows.get(j));
      int group = key.endsWith(">") ? 0 : key.endsWith("+") ? 1 : -1;
      if (group >= 0) {
        String inverse = key.substring(0, key.length() - 1) + (group == 0 ? "<" : "-");
        if (!keys.contains(inverse)) {
          total[group]++;
          byte[] observed = TorsionDB.getTorsionBinCounts(inverse);
          if (observed.length != 72) throw new AssertionError(inverse);
          int count = 0;
          boolean reverse = true;
          for (int i = 0; i < 72; i++) {
            int reflected = Math.floorMod(-i * 5, 360) / 5;
            if (stored[i] != observed[reflected]) count++;
            if (stored[i] != observed[71 - i]) reverse = false;
          }
          if (count > 0) failed[group]++;
          different[group] += count;
          if (!reverse) reverseFailures[group]++;
          if (!Arrays.equals(observed, TorsionDB.getTorsionBinCounts(inverse)))
            throw new AssertionError("unstable");
        }
      }
      if (!Arrays.equals(stored, TorsionDB.getTorsionBinCounts(key))) throw new AssertionError(key);
    }
    System.out.println("Stored " + ids.size());
    for (int k = 0; k < 2; k++)
      System.out.println(
          (k == 0 ? 360 : 180)
              + " "
              + total[k]
              + " "
              + failed[k]
              + " "
              + different[k]
              + " "
              + reverseFailures[k]);
    if (failed[0] + failed[1] != 0) throw new AssertionError("reflection");
  }
}
