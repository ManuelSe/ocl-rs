import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphBondMaskTest {
  // graphedit-001
  private static final boolean PIN = true;

  private static StereoMolecule pair(int z, boolean reverse) {
    var m = new StereoMolecule();
    m.addAtom(7);
    m.addAtom(z);
    m.addBond(reverse ? 1 : 0, reverse ? 0 : 1, z == 29 ? cBondTypeMetalLigand : cBondTypeSingle);
    return m;
  }

  @Test
  void missingEndpoints() {
    for (int z : new int[] {1, 29})
      for (boolean reverse : new boolean[] {false, true})
        for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP})
          for (boolean recognize : new boolean[] {false, true}) {
            var m = pair(z, reverse);
            m.ensureHelperArrays(level);
            var dest = new StereoMolecule();
            int[] map = {-3, -3};
            boolean[] included = {true};
            if (PIN) {
              assertThrows(
                  ArrayIndexOutOfBoundsException.class,
                  () -> m.copyMoleculeByBonds(dest, included, recognize, map));
              assertArrayEquals(new int[] {-1, z == 1 ? 0 : -1}, map);
            } else {
              assertSame(map, m.copyMoleculeByBonds(dest, included, recognize, map));
              assertArrayEquals(new int[] {0, 1}, map);
              assertEquals(2, dest.getAllAtoms());
              assertEquals(1, dest.getAllBonds());
              assertEquals(7, dest.getAtomicNo(0));
              assertEquals(z, dest.getAtomicNo(1));
              assertEquals(reverse ? 1 : 0, dest.getBondAtom(0, 0));
              assertEquals(reverse ? 0 : 1, dest.getBondAtom(1, 0));
              assertEquals(z == 1 ? 1 : 0, dest.getBondOrder(0));
              assertFalse(dest.isFragment());
            }
            assertEquals(2, m.getAllAtoms());
            assertEquals(1, m.getAllBonds());
          }
    // A protected H must also survive when the other edge is omitted.
    var src = new StereoMolecule();
    src.setHydrogenProtection(true);
    src.addBond(src.addAtom(6), src.addAtom(8), cBondTypeSingle);
    src.addBond(0, src.addAtom(1), cBondTypeSingle);
    src.ensureHelperArrays(cHelperNeighbours);
    var target = new StereoMolecule();
    boolean[] mask = {false, true};
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class,
          () -> src.copyMoleculeByBonds(target, mask, false, null));
    else {
      assertArrayEquals(new int[] {0, -1, 1}, src.copyMoleculeByBonds(target, mask, false, null));
      assertTrue(target.isFragment());
      assertEquals(2, target.getAllAtoms());
      assertEquals(1, target.getAtomicNo(1));
      assertEquals(1, target.getAllBonds());
    }
  }

  @Test
  void retainedIsotopeAndCharge() {
    var src = pair(1, false);
    src.setAtomMass(1, 2);
    var dest = new StereoMolecule();
    assertArrayEquals(
        new int[] {0, 1}, src.copyMoleculeByBonds(dest, new boolean[] {true}, false, null));
    assertEquals(2, dest.getAtomMass(1));
    var oxide = pair(8, false);
    oxide.setAtomCharge(0, 1);
    oxide.setAtomCharge(1, -1);
    oxide.addBond(0, oxide.addAtom(6), cBondTypeSingle);
    oxide.addBond(0, oxide.addAtom(6), cBondTypeSingle);
    oxide.addBond(0, oxide.addAtom(6), cBondTypeSingle);
    for (boolean keep : new boolean[] {false, true}) {
      var map =
          oxide.copyMoleculeByBonds(dest, new boolean[] {keep, true, true, true}, false, null);
      assertArrayEquals(keep ? new int[] {0, 1, 2, 3, 4} : new int[] {0, -1, 1, 2, 3}, map);
      assertEquals(keep ? 1 : 0, dest.getAtomCharge(0));
      assertEquals(keep ? 4 : 3, dest.getAllBonds());
      assertEquals(1, oxide.getAtomCharge(0));
      assertEquals(-1, oxide.getAtomCharge(1));
    }
  }
}
