import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class PendingFrames {
  public static void main(String[] args) {
    int visited = 0;
    for (int n = 2; n <= 8; n++) {
      int full = RelativeOrbit.full(n);
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
        for (int g = 1; g <= full; g++) {
          if (n >= 7 && g != RelativeOrbit.rev(n, g)) continue;
          for (int s = 0; s <= full; s++) {
            if (RelativeOrbit.arms(n, s) == 3 || RelativeOrbit.arms(n, s ^ g) == 3) continue;
            StereoMolecule m = RelativeOrbit.chain(n, s, g, type);
            String id = new Canonizer(m).getIDCode();
            int flags = 0;
            if (!id.equals(RelativeOrbit.id(n, s ^ g, g, type))) flags |= 1;
            if (!id.equals(
                RelativeOrbit.id(n, full ^ RelativeOrbit.rev(n, s), RelativeOrbit.rev(n, g), type)))
              flags |= 2;
            if (!id.equals(new IDCodeParser().getCompactMolecule(id).getIDCode())) flags |= 4;
            for (int j = 0; j < m.getAllAtoms() / 2; j++) m.swapAtoms(j, m.getAllAtoms() - j - 1);
            if (!id.equals(new Canonizer(m).getIDCode())) flags |= 8;
            Set<Integer> expected = TwoMasks.alternatives(n, s, List.of(g));
            if (!TwoMasks.decoded(id, n, type).equals(expected)) flags |= 16;
            System.out.println(n + " " + type + " " + g + " " + s + " " + flags + " " + id);
            visited++;
          }
        }
    }
    System.err.println("checked " + visited);
  }
}
