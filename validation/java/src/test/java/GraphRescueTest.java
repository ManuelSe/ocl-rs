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
    projectedHydrogen();
    incomingWedge();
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

  private static final int[] WEDGES = {cBondTypeUp, cBondTypeDown};

  private static StereoMolecule projection(int cl, int f, int h, int type) {
    var m = new StereoMolecule();
    m.addAtom(6);
    int[] atomic = {35, 17, 9, 1};
    int[] degrees = {0, cl, f, h};
    for (int i = 0; i < 4; i++) {
      int a = m.addAtom(atomic[i]);
      double radians = StrictMath.toRadians(degrees[i]);
      m.setAtomX(a, StrictMath.cos(radians));
      m.setAtomY(a, StrictMath.sin(radians));
      m.addBond(0, a, i == 3 ? type : cBondTypeSingle);
    }
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule implicit(StereoMolecule source, boolean atoms) {
    var out = new StereoMolecule();
    int[] map = new int[source.getAllAtoms()];
    boolean[] selected = new boolean[atoms ? map.length : source.getAllBonds()];
    Arrays.fill(selected, 0, selected.length - 1, true);
    if (atoms) source.copyMoleculeByAtoms(out, selected, false, map);
    else source.copyMoleculeByBonds(out, selected, false, map);
    out.setFragment(false);
    out.ensureHelperArrays(cHelperCIP);
    assertEquals(source.getAllAtoms() - 1, out.getAllAtoms());
    assertEquals(source.getAllBonds() - 1, out.getAllBonds());
    for (int i = 0; i < out.getAllAtoms(); i++) {
      assertEquals(i, map[i]);
      assertEquals(source.getAtomicNo(i), out.getAtomicNo(i));
      assertEquals(source.getAtomX(i), out.getAtomX(i));
      assertEquals(source.getAtomY(i), out.getAtomY(i));
    }
    assertEquals(1, out.getImplicitHydrogens(0));
    assertFalse(out.getStereoProblem(0));
    return out;
  }

  private void projectedHydrogen() {
    int count = 0;
    for (int cl = 30; cl < 330; cl += 15)
      for (int f = cl + 30; f <= 330; f += 15)
        for (int h = 30; h <= 330; h += 15) {
          if (Math.abs(h - cl) < 30 || Math.abs(h - f) < 30) continue;
          count++;
          int failures = 0;
          for (int type : WEDGES) {
            var m = projection(cl, f, h, type);
            assertFalse(m.getStereoProblem(0));
            int from = m.getAtomCIPParity(0);
            assertEquals(type == cBondTypeUp ? cAtomCIPParitySorP : cAtomCIPParityRorM, from);
            var atoms = implicit(m, true);
            var bonds = implicit(m, false);
            int to = atoms.getAtomCIPParity(0);
            assertTrue(to == cAtomCIPParityRorM || to == cAtomCIPParitySorP);
            assertEquals(to, bonds.getAtomCIPParity(0));
            assertEquals(from, m.getAtomCIPParity(0));
            if (from != to) failures++;
          }
          // In the pin both source enantiomers are copied to one configuration.
          assertEquals(PIN ? 1 : 0, failures, "Projection 0/" + cl + "/" + f + "/" + h);
        }
    assertEquals(2907, count);
  }

  private void incomingWedge() {
    for (int level :
        new int[] {
          cHelperParities, cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity
        })
      for (int type : WEDGES)
        for (int side : WEDGES) {
          var m = new StereoMolecule();
          double[][] xy = {
            {0, 0}, {1, 0}, {-.55, .85}, {-.55, -.85}, {1.55, .85}, {1.55, -.85}, {.5, .7}
          };
          int[] atomic = {6, 6, 17, 9, 35, 53, 1};
          for (int i = 0; i < atomic.length; i++) {
            m.addAtom(atomic[i]);
            m.setAtomX(i, xy[i][0]);
            m.setAtomY(i, xy[i][1]);
          }
          m.addBond(1, 0, side);
          m.addBond(0, 2, cBondTypeSingle);
          m.addBond(0, 3, cBondTypeSingle);
          m.addBond(1, 4, cBondTypeSingle);
          m.addBond(1, 5, cBondTypeSingle);
          m.addBond(0, 6, type);
          m.ensureHelperArrays(level);
          for (boolean atoms : new boolean[] {true, false}) {
            var out = implicit(m, atoms);
            m.ensureHelperArrays(cHelperCIP);
            assertEquals(1, out.getBondAtom(0, 0));
            assertEquals(side, out.getBondType(0));
            assertEquals(m.getAtomCIPParity(1), out.getAtomCIPParity(1));
            boolean retained = !PIN || type == cBondTypeDown;
            assertEquals(retained, m.getAtomCIPParity(0) == out.getAtomCIPParity(0));
            assertEquals(retained, m.getIDCode().equals(out.getIDCode()));
          }
        }
  }
}
