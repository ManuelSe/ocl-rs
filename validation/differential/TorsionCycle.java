import com.actelion.research.chem.conf.TorsionDB;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public final class TorsionCycle {
  public static void main(String[] args) throws Exception {
    var rows = new LinkedHashSet<String>();
    try (var r =
        new BufferedReader(
            new InputStreamReader(
                TorsionDB.class.getResourceAsStream("/resources/cod/torsionID.txt"),
                StandardCharsets.UTF_8))) {
      for (String id; (id = r.readLine()) != null; ) if (!rows.add(id)) throw new AssertionError();
    }
    if (rows.size() != 7382) throw new AssertionError();
    for (String id : new ArrayList<>(rows)) {
      if (id.endsWith(">") || id.endsWith("+"))
        rows.add(id.substring(0, id.length() - 1) + (id.endsWith(">") ? "<" : "-"));
    }
    if (rows.size() != 7705) throw new AssertionError();
    int span = Integer.parseInt(args[0]);
    if (span == 15) TorsionDB.initialize(TorsionDB.MODE_ANGLES);
    else TorsionDB.initialize(TorsionDB.MODE_ANGLES, span);
    double[] radians = new double[360];
    for (int i = 0; i < 360; i++) radians[i] = Math.toRadians(i - 180);
    int n = 0;
    for (String id : rows) {
      var peaks = TorsionDB.getTorsions(id);
      var f = TorsionDB.getTorsionFrequencies(id);
      var ranges = TorsionDB.getTorsionRanges(id);
      if (f.length != peaks.length || peaks.length == 0 || ranges.length != peaks.length)
        throw new AssertionError();
      var out = new StringBuilder().append(++n).append('\t');
      for (int j = 0; j < peaks.length; j++) {
        if (j > 0) out.append(';');
        out.append(peaks[j])
            .append(',')
            .append(f[j])
            .append(',')
            .append(ranges[j][0])
            .append(',')
            .append(ranges[j][1]);
      }
      out.append('\t');
      for (double angle : radians) {
        int color = TorsionDB.getTorsionStrainClass(id, angle);
        if (color < -1 || color > 2) throw new AssertionError();
        out.append((char) ('1' + color));
      }
      System.out.println(out);
    }
  }
}
