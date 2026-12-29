import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import java.util.Locale;
import java.util.Scanner;

/** Separate contact control. The caller supplies a pentane geometry facing the receptor. */
public class FlexibleContactProbe {
  public static void main(String[] args) {
    var in = new Scanner(System.in).useLocale(Locale.ROOT);
    int[] parent = {-1, 0, 1, 2, 3, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4};
    var m = new StereoMolecule();
    for (int i = 0; i < parent.length; i++) {
      int a = m.addAtom(i < 5 ? 6 : 1);
      if (i != 0) m.addBond(parent[i], a, 1);
      m.getAtomCoordinates(a).set(in.nextDouble(), in.nextDouble(), in.nextDouble());
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var pose = new LigandPose(new Conformer(m), MoveProbe.scoring(m), 0);
    var initial = pose.getState();
    for (int rotor = 0; rotor < 2; rotor++) {
      for (int turn : new int[] {0, -1, 1}) {
        double[] trial = initial.clone();
        trial[6 + rotor] += turn * Math.PI / 2;
        pose.setState(trial);
        System.out.println(pose.getContributions().get("PLP"));
      }
    }
  }
}
