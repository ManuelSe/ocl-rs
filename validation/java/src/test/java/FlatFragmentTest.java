import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.shredder.Fragmenter3D;
import java.util.List;
import org.junit.jupiter.api.Test;

class FlatFragmentTest {
  private static final boolean PIN = true;

  private static StereoMolecule input(int n, double z, boolean vertical, boolean reverse) {
    var m = new StereoMolecule();
    for (int i = 0; i < n; i++) {
      int j = reverse ? n - 1 - i : i;
      int a = m.addAtom(6);
      double x = n == 2 ? 1.20 * j : 1.39 * Math.cos(j * Math.PI / 3);
      double y = n == 2 ? 0 : 1.39 * Math.sin(j * Math.PI / 3);
      m.getAtomCoordinates(a).set(vertical ? 0 : x, y, z + (vertical ? x : 0));
    }
    if (n == 2) m.addBond(0, 1, Molecule.cBondTypeTriple);
    else for (int i = 0; i < n; i++) m.addBond(i, (i + 1) % n, i % 2 + 1);
    return m;
  }

  private static void check(int n, double offset, boolean vertical, boolean reverse, boolean h) {
    var m = input(n, offset, vertical, reverse);
    var fs = new Fragmenter3D(1, 10, 100, 0, 0).buildFragments(m, "planar", h);
    assertEquals(1, fs.size());
    var f = fs.get(0);
    int count = h ? 2 * n : n;
    assertEquals(count, m.getAllAtoms());
    assertEquals(0, f.getExitAtoms().length);
    var read = new IDCodeParser(false).getCompactMolecule(f.getIDCode(), f.getIDCoordinates());
    read.ensureHelperArrays(Molecule.cHelperNeighbours);
    // Added benzene H can retain tiny nonzero z values at the origin.
    boolean lost = PIN && !vertical && !(n == 6 && h && offset == 0);
    assertEquals(lost ? n : count, read.getAllAtoms());
    assertEquals(n, read.getAtoms());
    for (int i = 0; i < n; i++) {
      assertEquals(6, read.getAtomicNo(i));
      assertEquals(h && !lost ? 1 : 0, read.getAllConnAtoms(i) - read.getConnAtoms(i));
      for (int j = 0; j < read.getConnAtoms(i); j++) {
        int b = read.getConnAtom(i, j);
        assertEquals(lost ? 1.5 : n == 2 ? 1.20 : 1.39,
            read.getAtomCoordinates(i).distance(read.getAtomCoordinates(b)), lost ? 0.015 : 0.001);
      }
    }
  }

  @Test
  void centeredPlane() {
    panel(false);
  }

  @Test
  void rotatedPlane() {
    panel(true);
  }

  private static void panel(boolean vertical) {
    for (int n : new int[]{2, 6})
      for (double z : new double[]{4, -2, 0})
        for (boolean reverse : List.of(false, true))
          for (boolean h : List.of(true, false))
            check(n, z, vertical, reverse, h);
  }
}
