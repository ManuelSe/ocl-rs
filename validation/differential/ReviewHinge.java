import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.MultCoordFragIndex;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

public class ReviewHinge {
  static final double arm = 20.25, height = 3.7;

  static void check(boolean ok, String text) {
    if (!ok) throw new AssertionError(text);
  }

  static int bin(double distance) {
    double twice = distance * 2;
    check(Math.abs(twice - Math.rint(twice)) > 1e-5, "ambiguous bin");
    return (int) twice;
  }

  static byte[][][] panel(int n, boolean move) {
    var p = new MultCoordFragIndex[4];
    for (int i = 0; i < 4; i++) p[i] = new MultCoordFragIndex(new int[] {i});
    byte[][][] expected = new byte[4][4][80];
    for (int step = 0; step < 100; step++) {
      double chord = 3.25 + .5 * ((move ? 99 - step : step) % n);
      double dx = chord * chord / (2 * arm);
      double y = Math.sqrt(dx * (2 * arm - dx));
      double[][] points = {{0, 0, 0}, {arm, 0, 0}, {arm, 0, height}, {arm - dx, y, 0}};
      for (int i = 0; i < 4; i++) {
        double[] q = points[i];
        p[i].addCoord(
            move
                ? new Coordinates(-q[2] + 6, q[1] - 4, q[0] + 11)
                : new Coordinates(q[0], q[1], q[2]));
      }
      expected[0][1][bin(arm)]++;
      expected[0][2][bin(Math.hypot(arm, height))]++;
      expected[0][3][bin(arm)]++;
      expected[1][2][bin(height)]++;
      expected[1][3][bin(chord)]++;
      expected[2][3][bin(Math.hypot(chord, height))]++;
    }
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        var actual = MultCoordFragIndex.getDistHist(p[i], p[j]);
        check(Arrays.equals(expected[i][j], actual), "physical generation");
        expected[j][i] = expected[i][j];
      }
    return expected;
  }

  static final DescriptorHandlerFlexophore handler =
      DescriptorHandlerFlexophore.getDefaultInstance();

  static MolDistHist graph(int[] order, byte[][][] expected) {
    var graph = new MolDistHist(4);
    for (int i = 0; i < 4; i++) {
      var node = new PPNode();
      node.add(6 + order[i]);
      node.realize();
      graph.addNode(node);
    }
    graph.realize();
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) graph.setDistHist(i, j, expected[order[i]][order[j]].clone());
    return graph;
  }

  static String result(MolDistHist m, int[] order, byte[][][] h) {
    if (m == DescriptorHandlerFlexophore.FAILED_OBJECT) return "rejected";
    if (m == null || m.getNumPPNodes() != 4) return "wrong nodes";
    for (int i = 0; i < 4; i++) check(m.getNode(i).getInteractionType(0) == 6 + order[i], "order");
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++)
        if (!Arrays.equals(m.getDistHist(j, i), h[order[i]][order[j]])) return "changed";
    return "pass";
  }

  static final List<String> records = new ArrayList<>();
  static final Map<String, Integer> counts = new TreeMap<>();
  static int failed = 0;

  static void visit(int n, int[] order, int pos, byte[][][] h, List<String> replay) {
    if (pos < 4) {
      for (int i = pos; i < 4; i++) {
        int tmp = order[pos];
        order[pos] = order[i];
        order[i] = tmp;
        visit(n, order, pos + 1, h, replay);
        order[i] = order[pos];
        order[pos] = tmp;
      }
      return;
    }
    var m = graph(order, h);
    String wire = replay == null ? handler.encode(m) : replay.get(records.size());
    records.add(wire);
    String status = result(handler.decode(wire), order, h);
    check(
        status.equals(result(handler.decode(wire.getBytes(StandardCharsets.UTF_8)), order, h)),
        "text/byte disagreement");
    if (status.equals("pass")) {
      check(handler.encode(handler.decode(wire)).equals(wire), "unstable record");
      for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
          check(Arrays.equals(m.getDistHist(i, j), h[order[i]][order[j]]), "input mutation");
    } else failed++;
    counts.merge(n + " " + status, 1, Integer::sum);
  }

  public static void main(String[] args) throws Exception {
    List<String> replay =
        args.length == 2 && args[0].equals("read") ? Files.readAllLines(Path.of(args[1])) : null;
    for (int n : new int[] {1, 62, 63, 64, 65, 68, 73}) {
      var h = panel(n, false);
      check(Arrays.deepEquals(h, panel(n, true)), "motion or frame order");
      int[] occupied = new int[2];
      for (int k = 0; k < 80; k++)
        for (int i = 1; i <= 2; i++) if (h[i][3][k] != 0) occupied[i - 1]++;
      check(occupied[0] == n, "occupancy");
      System.out.println("varying edges " + Arrays.toString(occupied));
      visit(n, new int[] {0, 1, 2, 3}, 0, h, replay);
    }
    if (args.length == 2 && args[0].equals("write")) Files.write(Path.of(args[1]), records);
    System.out.println("version " + handler.getVersion());
    counts.forEach((k, v) -> System.out.println(k + " " + v));
    check(failed == 0, "failed " + failed + "/" + records.size());
  }
}
