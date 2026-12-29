import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.RingCollection;
import com.actelion.research.chem.StereoMolecule;
import java.util.Arrays;

/** Emit exact ordered cycle lists on every five-vertex labelled simple graph. */
public class RingWalkPaths {
  public static void main(String[] args) {
    for (int bits = 0; bits < 1024; bits++)
      for (int direction : new int[] {1, -1}) {
        var m = new StereoMolecule();
        for (int i = 0; i < 5; i++) m.addAtom(6);
        int k = 0;
        for (int i = 0; i < 5; i++)
          for (int j = 0; j < i; j++) {
            if ((bits & (1 << k++)) != 0)
              m.addBond(direction == 1 ? i : j, direction == 1 ? j : i, 1);
          }
        m.ensureHelperArrays(Molecule.cHelperNeighbours);
        for (int bound : new int[] {3, 4, 5, 7, 100}) {
          var rings = new RingCollection(m, RingCollection.MODE_SMALL_RINGS_ONLY, bound);
          var line = new StringBuilder(bits + " " + direction + " " + bound);
          for (int i = 0; i < rings.getSize(); i++)
            line.append(" ")
                .append(Arrays.toString(rings.getRingAtoms(i)))
                .append(Arrays.toString(rings.getRingBonds(i)));
          System.out.println(line);
        }
      }
  }
}
