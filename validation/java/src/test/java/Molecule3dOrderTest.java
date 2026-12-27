import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dOrderTest {
  // molecule3d-005
  private static final boolean PIN = true;

  private static Molecule3D ligand(int n) {
    var m = new Molecule3D();
    for (int i = 0; i < n; i++) m.setAtomFlags(m.addAtom(6), LIGAND);
    assertEquals(n, m.getNMovables());
    return m;
  }

  @Test
  void editsAfterCounting() {
    var m = ligand(1);
    m.addAtom(6);
    assertEquals(PIN ? 1 : 2, m.getNMovables());
    var pair = ligand(2);
    pair.deleteAtom(1);
    assertEquals(PIN ? 2 : 1, pair.getNMovables());
    pair.deleteAtom(0);
    assertEquals(PIN ? 2 : 0, pair.getNMovables());
    for (Molecule src : new Molecule[] {new StereoMolecule(), new Molecule3D()}) {
      var dest = ligand(1);
      src.copyAtom(dest, src.addAtom(8), 0, 0);
      assertEquals(PIN ? 1 : 2, dest.getNMovables());
    }
    var mixed = ligand(3);
    mixed.setAtomFlags(2, RIGID);
    assertEquals(2, mixed.getNMovables());
    mixed.swapAtoms(1, 2);
    assertEquals(2, mixed.getNMovables());
    assertEquals(PIN, mixed.isAtomFlag(1, RIGID));
  }

  @Test
  void partitions() {
    for (int n = 0; n <= 6; n++)
      for (int mask = 0; mask < (1 << n); mask++) {
        var m = new Molecule3D(1, 1);
        int movable = n - Integer.bitCount(mask);
        boolean ordered = true;
        for (int i = 0; i < n; i++) {
          int a = m.addAtom(6);
          boolean fixed = (mask & (1 << i)) != 0;
          m.setAtomFlags(a, fixed ? RIGID : LIGAND);
          m.setAtomSequence(a, i);
          m.setAtomX(a, i + 0.5);
          m.setPartialCharge(a, i / 16.0);
          if (i > 0) m.addBond(i - 1, i, cBondTypeSingle);
          if (fixed != (i >= movable)) ordered = false;
        }
        assertEquals(ordered, m.isMoleculeInOrder());
        assertFalse(m.reorderAtoms());
        assertEquals(movable, m.getNMovables());
        int seen = 0;
        for (int i = 0; i < n; i++) {
          int id = m.getAtomSequence(i);
          seen |= 1 << id;
          assertEquals(i >= movable, m.isAtomFlag(i, RIGID));
          assertEquals((mask & (1 << id)) != 0, m.isAtomFlag(i, RIGID));
          assertEquals(id + 0.5, m.getAtomX(i));
          assertEquals(id / 16.0, m.getPartialCharge(i));
        }
        assertEquals((1 << n) - 1, seen);
        for (int b = 0; b < n - 1; b++) {
          assertEquals(b, m.getAtomSequence(m.getBondAtom(0, b)));
          assertEquals(b + 1, m.getAtomSequence(m.getBondAtom(1, b)));
        }
      }
  }
}
