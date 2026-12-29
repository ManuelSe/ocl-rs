import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import java.io.BufferedReader;
import java.io.InputStreamReader;

/** Consecutive proposals on one pentane pose. No acceptance or minimization. */
public class PosePathProbe {
  public static void main(String[] args) throws Exception {
    // Reuse the frozen first-move fixture without changing its source digest.
    var fixture = FlexibleMoveProbe.class.getDeclaredMethod("pentane", int.class);
    fixture.setAccessible(true);
    var plus = (StereoMolecule) fixture.invoke(null, 1);
    var minus = (StereoMolecule) fixture.invoke(null, -1);
    var first = MoveProbe.scoring(plus);
    var second = MoveProbe.scoring(minus);
    long saved = LigandPose.SEED;
    try (var reader = new BufferedReader(new InputStreamReader(System.in))) {
      for (String line; (line = reader.readLine()) != null; ) {
        String[] input = line.split(" ");
        LigandPose.SEED = Long.parseLong(input[0]);
        boolean odd = input[1].equals("-1");
        var pose = new LigandPose(new Conformer(odd ? minus : plus), odd ? second : first, 0);
        double[] original = pose.getState().clone();
        if (original.length != 8) throw new AssertionError("expected two torsions");
        for (int step = 1; step <= 8; step++) {
          pose.randomPerturbation();
          var row = new StringBuilder(line).append(' ').append(step);
          for (double x : original) row.append(' ').append(x);
          for (double x : pose.getState()) row.append(' ').append(x);
          for (double x : pose.getCartState()) row.append(' ').append(x);
          System.out.println(row.append(' ').append(pose.getContributions().get("PLP")));
        }
      }
    } finally {
      LigandPose.SEED = saved;
    }
  }
}
