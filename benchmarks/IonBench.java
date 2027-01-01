import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.ReactionCenterMapper;
import java.util.*;
import java.util.concurrent.*;

public class IonBench {
  static StereoMolecule side(int n) {
    var m = new StereoMolecule(n, 1);
    for (int i = 0; i < n; i++) m.setAtomCharge(m.addAtom(11), 1);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  static class Input {
    final int n, count;
    final StereoMolecule r, p;
    final boolean[][] veto;
    final int[] x, y, left, right;

    Input(int n, String pattern, boolean repair) {
      this.n = n;
      r = side(n);
      p = side(n);
      x = new int[n];
      y = new int[n];
      left = new int[n];
      right = new int[n];
      veto = pattern.equals("open") ? null : new boolean[n][];
      boolean[] mask = new boolean[n];
      Arrays.fill(mask, n / 2, n, true);
      if (veto != null)
        for (int i = 0; i < n; i++) {
          if (switch (pattern) {
            case "fixed" -> i < n / 2;
            case "forced" -> i >= n / 2;
            case "short" -> true;
            default -> throw new IllegalArgumentException();
          }) veto[i] = mask;
        }
      boolean rotate = pattern.equals("forced") && repair;
      count = pattern.equals("short") || pattern.equals("forced") && !repair ? n / 2 : n;
      for (int i = 0; i < count; i++) {
        left[i] = i + 1;
        right[rotate ? (i + n / 2) % n : i] = i + 1;
      }
    }

    long measure(int batch) {
      long start = System.nanoTime();
      for (int i = 0; i < batch; i++) {
        Arrays.fill(x, 0);
        Arrays.fill(y, 0);
        int mapped = new ReactionCenterMapper(r, p, x, y, 0, veto).getMappedAtomCount();
        if (mapped != count || !Arrays.equals(x, left) || !Arrays.equals(y, right))
          throw new AssertionError();
      }
      return System.nanoTime() - start;
    }
  }

  public static void main(String[] args) throws Exception {
    boolean repair = Boolean.parseBoolean(args[0]);
    int workers = Integer.parseInt(args[1]);
    int warm = Integer.parseInt(args[2]), samples = Integer.parseInt(args[3]);
    var pool = Executors.newFixedThreadPool(workers);
    try {
      for (int k = 4; k < args.length; k++) {
        var spec = args[k].split(",");
        int n = Integer.parseInt(spec[0]), batch = Integer.parseInt(spec[2]);
        var tasks = new ArrayList<Callable<Long>>();
        for (int w = 0; w < workers; w++) {
          var input = new Input(n, spec[1], repair);
          input.measure(1);
          tasks.add(() -> input.measure(batch));
        }
        for (int j = -warm; j < samples; j++) {
          long start = System.nanoTime();
          var result = pool.invokeAll(tasks);
          long duration = System.nanoTime() - start;
          var line = new StringBuilder(args[k] + "," + j + "," + duration);
          for (var worker : result) line.append(',').append(worker.get());
          System.out.println(line);
        }
      }
    } finally {
      pool.shutdownNow();
    }
  }
}
