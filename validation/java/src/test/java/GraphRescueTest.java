import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphRescueTest {
  // graphedit-003
  private static final boolean PIN = true;

  private static StereoMolecule halo(int type, int sign, boolean reverse) {
    var m = new StereoMolecule();
    double[][] xy = {{0, 0}, {1, 0}, {-0.55, 0.85}, {-0.55, -0.85}, {0.5, 0.7}};
    int[] z = {6, 35, 17, 9, 1};
    for (int i = 0; i < 5; i++) {
      m.addAtom(z[i]);
      m.setAtomX(i, xy[i][0]);
      m.setAtomY(i, xy[i][1] * sign);
      if (i > 0) {
        boolean flip = reverse && i != 4;
        m.addBond(flip ? i : 0, flip ? 0 : i, i == 4 ? type : cBondTypeSingle);
      }
    }
    return m;
  }

  private static StereoMolecule removeH(StereoMolecule m, boolean atoms, boolean rings) {
    var dest = new StereoMolecule();
    int[] map = new int[5];
    if (atoms)
      m.copyMoleculeByAtoms(dest, new boolean[] {true, true, true, true, false}, rings, map);
    else m.copyMoleculeByBonds(dest, new boolean[] {true, true, true, false}, rings, map);
    assertArrayEquals(new int[] {0, 1, 2, 3, -1}, map);
    assertTrue(dest.isFragment());
    dest.setFragment(false);
    dest.ensureHelperArrays(cHelperCIP);
    assertEquals(1, dest.getImplicitHydrogens(0));
    return dest;
  }

  @Test
  void replaceWedgedHydrogen() {
    for (int type : new int[] {cBondTypeUp, cBondTypeDown})
      for (int sign : new int[] {-1, 1})
        for (boolean reverse : new boolean[] {false, true})
          for (boolean atoms : new boolean[] {false, true})
            for (boolean rings : new boolean[] {false, true})
              for (int level : new int[] {cHelperParities, cHelperCIP}) {
                for (int omitted = 1; omitted <= 5; omitted++) {
                  var src = halo(type, sign, reverse);
                  if (omitted <= 4) {
                    // Methyl replaces H as the lowest-priority ligand. Move it through every index.
                    src.setAtomicNo(4, 6);
                    src.swapAtoms(omitted, 4);
                  }
                  src.ensureHelperArrays(level);
                  StereoMolecule out;
                  if (omitted == 5) out = removeH(src, atoms, rings);
                  else {
                    out = new StereoMolecule();
                    if (atoms) {
                      boolean[] keep = {true, true, true, true, true};
                      keep[omitted] = false;
                      src.copyMoleculeByAtoms(out, keep, rings, null);
                    } else
                      src.copyMoleculeByBonds(
                          out, new boolean[] {true, true, true, false}, rings, null);
                    out.setFragment(false);
                    out.ensureHelperArrays(cHelperCIP);
                  }
                  src.ensureHelperArrays(cHelperCIP);
                  int expected =
                      ((type == cBondTypeUp) == (sign > 0))
                          ? cAtomCIPParitySorP
                          : cAtomCIPParityRorM;
                  assertEquals(expected, src.getAtomCIPParity(0));
                  assertEquals(type, src.getBondType(3));
                  boolean inverted = PIN && type == cBondTypeUp;
                  assertEquals(inverted ? 3 - expected : expected, out.getAtomCIPParity(0));
                  if (omitted == 5)
                    assertEquals(!inverted, src.getIDCode().equals(out.getIDCode()));
                }
              }
  }

  @Test
  void fullCopyAndHydrogenRemoval() {
    for (int type : new int[] {cBondTypeUp, cBondTypeDown}) {
      var m = halo(type, 1, false);
      m.ensureHelperArrays(cHelperCIP);
      var copy = new StereoMolecule();
      m.copyMoleculeByAtoms(copy, new boolean[] {true, true, true, true, true}, false, null);
      assertEquals(type, copy.getBondType(3));
      assertEquals(m.getIDCode(), copy.getIDCode());
      copy.removeExplicitHydrogens(true);
      assertEquals(4, copy.getAllAtoms());
      assertEquals(m.getIDCode(), copy.getIDCode());
    }
  }
}
