import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphRootFragmentTest {
  // Additional graph-003 cases, invoked from the existing regression.

  private static StereoMolecule complex(boolean reverse) {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(7), m.addAtom(6), cBondTypeSingle);
    m.addAtom(29);
    m.addBond(reverse ? 2 : 0, reverse ? 0 : 2, cBondTypeMetalLigand);
    return m;
  }

  static void crossingMetalEdge(boolean pinned) {
    for (boolean reverse : new boolean[] {false, true})
      for (int root = 0; root < 3; root++)
        for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
          var src = complex(reverse);
          src.ensureHelperArrays(level);
          boolean copper = root == 2;
          assertArrayEquals(copper ? new int[] {2} : new int[] {0, 1}, src.getFragmentAtoms(root));
          assertArrayEquals(new int[] {0, 1, 2}, src.getFragmentAtoms(root, true));
          for (boolean supplied : new boolean[] {false, true}) {
            var dest = new StereoMolecule();
            dest.addAtom(18);
            int[] map = supplied ? new int[] {-1, -1, -1} : null;
            dest.addFragment(src, root, map);
            if (supplied)
              assertArrayEquals(
                  copper ? new int[] {-1, -1, 1} : new int[] {1 + root, 2 - root, -1}, map);
            assertEquals(copper ? 2 : 3, dest.getAllAtoms());
            assertEquals(18, dest.getAtomicNo(0));
            assertEquals(src.getAtomicNo(root), dest.getAtomicNo(1));
            int internal = copper ? 0 : 1;
            boolean spurious = pinned && reverse == copper;
            assertEquals(internal + (spurious ? 1 : 0), dest.getAllBonds());
            if (spurious) {
              assertEquals(supplied ? -1 : 0, dest.getBondAtom(1, internal));
              assertEquals(cBondTypeMetalLigand, dest.getBondType(internal));
            } else {
              dest.ensureHelperArrays(cHelperNeighbours);
              assertEquals(0, dest.getAllConnAtomsPlusMetalBonds(0));
              if (!copper) assertEquals(0, dest.getBond(1, 2));
            }
          }
        }
  }

  @Test
  void internalMetalEdge() {
    var src = complex(false);
    src.addBond(1, 2, cBondTypeSingle);
    var m = new StereoMolecule();
    int[] map = new int[3];
    m.addFragment(src, 2, map);
    assertArrayEquals(new int[] {2, 1, 0}, map);
    assertEquals(3, m.getAllBonds());
    assertEquals(cBondTypeMetalLigand, m.getBondType(1));
    assertEquals(2, m.getBondAtom(0, 1));
    assertEquals(0, m.getBondAtom(1, 1));
  }
}
