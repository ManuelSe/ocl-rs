import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class SpiroFrames {
  public static void main(String[] args) {
    var scan = new Scanner(System.in);
    int[] levels = {
      cHelperNeighbours,
      cHelperRings,
      cHelperParities,
      cHelperCIP,
      cHelperSymmetrySimple,
      cHelperSymmetryStereoHeterotopicity
    };
    while (scan.hasNext()) {
      String k = scan.next();
      var m = new StereoMolecule();
      for (int i = 0; i < 11; i++) m.addAtom(scan.nextInt());
      for (int i = 0; i < 11; i++) {
        m.setAtomX(i, scan.nextInt());
        m.setAtomY(i, scan.nextInt());
        m.setAtomZ(i, scan.nextInt());
      }
      for (int i = 0; i < 4; i++) {
        m.addBond(0, i + 3, 1);
        m.addBond(1 + i / 2, i + 3, 1);
        m.addBond(i + 3, i + 7, 1);
      }
      String baseline = null;
      for (int level : levels) {
        for (int swap = 0; swap < 11; swap++) {
          var copy = new StereoMolecule(m);
          if (swap != 0) copy.swapAtoms(0, swap);
          copy.ensureHelperArrays(level);
          copy.ensureHelperArrays(cHelperCIP);
          String outcome =
              (copy.getChirality() >>> 16)
                  + " "
                  + copy.getStereoCenterCount()
                  + " "
                  + copy.getIDCode();
          if (baseline == null) baseline = outcome;
          if (!baseline.equals(outcome))
            throw new AssertionError(k + " " + level + " " + swap + " " + baseline + " " + outcome);
        }
      }
      System.out.println(k + " " + m.getAtomicNo(10) + " " + baseline);
    }
  }
}
