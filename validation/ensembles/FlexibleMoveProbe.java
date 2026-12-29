import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.util.Arrays;

/** One unrestricted first move of pentane. The second input field is the z reflection sign. */
public class FlexibleMoveProbe {
  private static StereoMolecule pentane(int sign) {
    int[][] sites = {{-2, -2, 0}, {-1, -1, 1}, {0, 0, 0}, {-1, 1, -1}, {-2, 2, 0}};
    var m = new StereoMolecule();
    double cc = 1.54 / Math.sqrt(3), ch = 1.09 / Math.sqrt(3);
    for (int i = 0; i < 5; i++) {
      int[] q = sites[i];
      m.getAtomCoordinates(m.addAtom(6)).set(q[0] * cc, q[1] * cc, q[2] * sign * cc);
      if (i != 0) m.addBond(i - 1, i, 1);
    }
    for (int i = 0; i < 5; i++) {
      int[] q = sites[i];
      for (int x : new int[] {-1, 1})
        for (int y : new int[] {-1, 1}) {
          int z = (i % 2 == 0 ? 1 : -1) * x * y;
          int[] neighbor = {q[0] + x, q[1] + y, q[2] + z};
          if ((i > 0 && Arrays.equals(neighbor, sites[i - 1]))
              || (i < 4 && Arrays.equals(neighbor, sites[i + 1]))) continue;
          int h = m.addAtom(1);
          m.addBond(i, h, 1);
          m.getAtomCoordinates(h)
              .set(q[0] * cc + x * ch, q[1] * cc + y * ch, sign * (q[2] * cc + z * ch));
        }
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    if (m.getAllAtoms() != 17 || m.getAtoms() != 5) throw new AssertionError("pentane");
    return m;
  }

  public static void main(String[] args) throws Exception {
    var a = pentane(1);
    var b = pentane(-1);
    var first = MoveProbe.scoring(a);
    var second = MoveProbe.scoring(b);
    var reader = new BufferedReader(new InputStreamReader(System.in));
    long saved = LigandPose.SEED;
    try {
      for (String line; (line = reader.readLine()) != null; ) {
        String[] parts = line.split(" ");
        LigandPose.SEED = Long.parseLong(parts[0]);
        boolean reflected =
            switch (parts[1]) {
              case "1" -> false;
              case "-1" -> true;
              default -> throw new IllegalArgumentException();
            };
        var pose = new LigandPose(new Conformer(reflected ? b : a), reflected ? second : first, 0);
        double[] state = pose.getState();
        if (state.length != 8) throw new AssertionError("expected two torsions");
        var row = new StringBuilder(line);
        for (double x : state) row.append(' ').append(x);
        pose.randomPerturbation();
        for (double x : pose.getState()) row.append(' ').append(x);
        for (double x : pose.getCartState()) row.append(' ').append(x);
        System.out.println(row.append(' ').append(pose.getContributions().get("PLP")));
      }
    } finally {
      LigandPose.SEED = saved;
    }
  }
}
