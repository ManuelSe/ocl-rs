import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class GraphEsrMergeTest {
  // graphedit-004
  private static final boolean PIN = true;

  private static StereoMolecule axis() {
    var m = new SmilesParser().parseMolecule("Brc1cccc(Cl)c1-c1c(F)cccc1I");
    m.ensureHelperArrays(cHelperCIP);
    assertTrue(m.isBINAPChiralityBond(8));
    return m;
  }

  private static StereoMolecule tetra(int type, int group) {
    var m = new SmilesParser().parseMolecule("F[C@H](Cl)Br");
    m.ensureHelperArrays(cHelperCIP);
    assertTrue(m.isAtomStereoCenter(1));
    m.setAtomESR(1, type, group);
    return m;
  }

  private static StereoMolecule slots(int type, int count) {
    // Exercise the representation boundary directly, without asking for stereo perception.
    var m = new StereoMolecule();
    for (int i = 0; i < count; i++) m.setAtomESR(m.addAtom(6), type, 31 - i);
    return m;
  }

  @Test
  void sparseGroups() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      for (boolean highlighted : new boolean[] {false, true}) {
        var dest = tetra(type, 0);
        var src = axis();
        src.setBondESR(8, type, 31);
        src.setBondBackgroundHiliting(8, highlighted);
        int b = dest.getAllBonds() + 8;
        int[] map = dest.addMolecule(src);
        assertEquals(4, map[0]);
        assertEquals(0, dest.getAtomESRGroup(1));
        assertEquals(type, dest.getBondESRType(b));
        assertEquals(PIN ? 0 : 1, dest.getBondESRGroup(b));
        assertEquals(PIN || highlighted, dest.isBondBackgroundHilited(b));
        assertEquals(31, src.getBondESRGroup(8));
        assertEquals(highlighted, src.isBondBackgroundHilited(8));
      }
      for (int count = 1; count <= 31; count++) {
        var dest = slots(type, count);
        var src = axis();
        src.setAtomESR(0, type, 31);
        src.setBondESR(8, type, 31);
        var map = dest.addMolecule(src, src.getAllAtoms(), src.getAllBonds());
        assertEquals(PIN ? 31 : count, dest.getAtomESRGroup(map[0]));
        assertEquals(PIN ? 0 : count, dest.getBondESRGroup(8));
        assertEquals(PIN, dest.isBondBackgroundHilited(8));
        for (int i = 0; i < count; i++) assertEquals(count - 1 - i, dest.getAtomESRGroup(i));
      }
      // Three distinct incoming labels, two shared between atom and bond sites.
      var dest = slots(type, 2);
      var src = new StereoMolecule();
      for (int i = 0; i < 4; i++) src.addAtom(6);
      src.setAtomESR(0, type, 30);
      src.setAtomESR(1, type, 31);
      src.setAtomESR(2, type, 3);
      src.setBondESR(src.addBond(0, 1, cBondTypeSingle), type, 31);
      src.setBondESR(src.addBond(2, 3, cBondTypeSingle), type, 30);
      dest.addMolecule(src);
      assertEquals(PIN ? 31 : 3, dest.getAtomESRGroup(2));
      assertEquals(PIN ? 31 : 4, dest.getAtomESRGroup(3));
      assertEquals(PIN ? 5 : 2, dest.getAtomESRGroup(4));
      assertEquals(PIN ? 0 : 4, dest.getBondESRGroup(0));
      assertEquals(PIN ? 0 : 3, dest.getBondESRGroup(1));
      // One selected group fits, even though the source as a whole would not.
      for (boolean range : new boolean[] {false, true}) {
        var target = slots(type, 31);
        var groups = slots(type, 2);
        groups.setAtomQueryFeature(1, cAtomQFExcludeGroup, true);
        int[] selected =
            range
                ? target.addMolecule(groups, 0, 1, 0, 0, true)
                : target.addMolecule(groups, 2, 0, false);
        assertEquals(31, selected[0]);
        assertEquals(32, target.getAllAtoms());
        assertEquals(31, target.getAtomESRGroup(31));
      }
      // Source and destination may be the same object, including for a partial append.
      var selfRange = slots(type, 31);
      int[] added = selfRange.addMolecule(selfRange, 0, 1, 0, 0, true);
      assertEquals(31, selfRange.getAtomESRGroup(added[0]));
      rejectExcess(type);
    }
  }

  private static void rejectExcess(int type) {
    var dest = slots(type, 31);
    int other = type == cESRTypeOr ? cESRTypeAnd : cESRTypeOr;
    dest.setAtomESR(dest.addAtom(8), other, 17);
    dest.setName("preserve");
    dest.ensureHelperArrays(cHelperRings);
    var src = slots(type, 2);
    src.setFragment(true);
    src.ensureHelperArrays(cHelperRings);
    int status = dest.getHelperArrayStatus();
    int capacity = dest.getMaxAtoms();
    int srcStatus = src.getHelperArrayStatus();
    if (PIN) {
      dest.addMolecule(src);
      assertEquals(34, dest.getAllAtoms());
      assertEquals(31, dest.getAtomESRGroup(32));
      assertEquals(31, dest.getAtomESRGroup(33));
    } else {
      assertThrows(IllegalArgumentException.class, () -> dest.addMolecule(src));
      assertEquals(32, dest.getAllAtoms());
      assertEquals(0, dest.getAllBonds());
      assertEquals(status, dest.getHelperArrayStatus());
      assertEquals(capacity, dest.getMaxAtoms());
      assertFalse(dest.isFragment());
      assertEquals("preserve", dest.getName());
      for (int a = 0; a < 31; a++) assertEquals(31 - a, dest.getAtomESRGroup(a));
      assertEquals(17, dest.getAtomESRGroup(31));
    }
    assertEquals(srcStatus, src.getHelperArrayStatus());
    assertEquals(31, src.getAtomESRGroup(0));
    assertEquals(30, src.getAtomESRGroup(1));
  }

  @Test
  void inRangeOffsets() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      int other = type == cESRTypeOr ? cESRTypeAnd : cESRTypeOr;
      var self = tetra(type, 31);
      int[] selfMap = self.addMolecule(self);
      assertEquals(0, self.getAtomESRGroup(1));
      assertEquals(1, self.getAtomESRGroup(selfMap[1]));
      var src = axis();
      src.setBondESR(8, type, 30);
      var dst = tetra(type, 3);
      dst.addMolecule(src);
      assertEquals(0, dst.getAtomESRGroup(1));
      assertEquals(31, dst.getBondESRGroup(11));
      assertFalse(dst.isBondBackgroundHilited(11));
      src.setBondESR(8, type, 31);
      var independent = slots(other, 32);
      independent.addMolecule(src);
      assertEquals(31, independent.getBondESRGroup(8));
      assertFalse(independent.isBondBackgroundHilited(8));
      assertEquals(1, independent.renumberESRGroups(type));
      assertEquals(0, independent.getBondESRGroup(8));
      assertEquals(32, independent.renumberESRGroups(other));
      var unchanged = new StereoMolecule();
      unchanged.addAtom(6);
      unchanged.addAtom(6);
      src.copyBond(unchanged, 8, 0, 0, 0, 1, false);
      assertEquals(31, unchanged.getBondESRGroup(0));
    }
  }
}
