import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SSSearcher.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class BondRingRangeTest {
  private static final boolean PIN = true;

  private static StereoMolecule pair(int code) {
    StereoMolecule q = new StereoMolecule();
    q.addAtom(6);
    q.addAtom(6);
    q.addBond(0, 1, cBondTypeSingle);
    q.setFragment(true);
    q.setBondQueryFeature(0, code << cBondQFRingSizeShift, true);
    return q;
  }

  private static StereoMolecule cycle(int size) {
    StereoMolecule ring = new StereoMolecule();
    for (int i = 0; i < size; i++) ring.addAtom(6);
    for (int i = 0; i < size; i++) ring.addBond(i, (i + 1) % size, cBondTypeSingle);
    ring.ensureHelperArrays(cHelperRings);
    for (int b = 0; b < size; b++) assertEquals(size, ring.getBondRingSize(b));
    return ring;
  }

  private static void scan(int code, int first, int last) {
    var q = pair(code);
    var search = new SSSearcher();
    search.setFragment(q);
    for (int n = 3; n <= 16; n++) {
      var target = cycle(n);
      search.setMolecule(target);
      boolean allow = n >= first && n <= last;
      assertEquals(allow, search.isFragmentInMolecule(), "size " + n);
      assertEquals(
          allow ? n : 0, search.findFragmentInMolecule(cCountModeOverlapping, cDefaultMatchMode));
      assertEquals(
          allow ? 2 * n : 0, search.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode));
    }
    search.setMolecule(new SmilesParser().parseMolecule("CCCC"));
    assertFalse(search.isFragmentInMolecule());
  }

  @Test
  void middleRange() {
    scan(1, 8, PIN ? 12 : 11);
  }

  @Test
  void otherRanges() {
    scan(2, 12, 16);
    for (int n = 3; n <= 7; n++) scan(n, n, n);
  }

  @Test
  void indexedBoundary() {
    var search = new SSSearcherWithIndex();
    for (int code : new int[] {1, 2}) {
      String id = pair(code).getIDCode();
      var q = new IDCodeParser(false).getCompactMolecule(id);
      assertEquals(code << cBondQFRingSizeShift, q.getBondQueryFeatures(0) & cBondQFRingSize);
      search.setFragment(id, (long[]) null);
      for (int n : new int[] {11, 12, 13}) {
        search.setMolecule(cycle(n), (long[]) null);
        boolean match = code == 1 ? n < 12 || (PIN && n == 12) : n >= 12;
        assertEquals(match, search.isFragmentInMolecule());
        assertEquals(match, search.isFragmentInMoleculeWithoutIndex());
      }
    }
  }
}
