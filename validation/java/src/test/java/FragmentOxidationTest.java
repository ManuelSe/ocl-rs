import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class FragmentOxidationTest {
  private static final boolean PIN = true;
  private static final int[] STATES = {-4, -2, 0, 2, 4};

  private static StereoMolecule carbon(int state) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setFragment(true);
    m.setAtomQueryFeature(
        0, (long) (state + cAtomQFOxidationStateOffset) << cAtomQFOxidationStateShift, true);
    return m;
  }

  @Test
  void storedTargets() {
    for (int state : STATES) {
      var filter = new SubstructureFilter(carbon(state));
      for (int target : STATES) {
        var stored = carbon(target);
        var restored = new IDCodeParser(false).getCompactMolecule(stored.getIDCode());
        assertTrue(restored.isFragment());
        assertEquals(
            target + 7,
            (restored.getAtomQueryFeatures(0) & cAtomQFOxidationState)
                >> cAtomQFOxidationStateShift);
        for (var t : new StereoMolecule[] {stored, restored}) {
          t.ensureHelperArrays(cHelperRings);
          assertEquals(0, t.getOxidationState(0)); // incomplete fragment has no explicit bonds
          assertEquals(PIN ? state == 0 : state == target, filter.moleculeQualifies(t));
        }
      }
    }
  }

  @Test
  void indexed() {
    var search = new SSSearcherWithIndex();
    for (int state : STATES) {
      search.setFragment(carbon(state).getIDCode(), (long[]) null);
      for (int target : STATES) {
        search.setMolecule(carbon(target).getIDCode(), (long[]) null);
        boolean expected = PIN ? state == 0 : state == target;
        assertEquals(expected, search.isFragmentInMolecule());
        assertEquals(expected, search.isFragmentInMoleculeWithoutIndex());
      }
    }
  }

  @Test
  void ordinaryCarbon() {
    String[] formulas = {"C", "CO", "C=O", "OC=O", "O=C=O"};
    for (int state : STATES) {
      var query = carbon(state);
      var filter = new SubstructureFilter(query);
      for (int i = 0; i < formulas.length; i++) {
        var m = new SmilesParser().parseMolecule(formulas[i]);
        assertFalse(m.isFragment());
        assertEquals(state == STATES[i], filter.moleculeQualifies(m));
      }
    }
  }

  @Test
  void fallback() {
    var bare = new StereoMolecule();
    bare.addAtom(6);
    bare.setFragment(true);
    var filter = new SubstructureFilter(bare);
    for (int state : STATES) {
      assertTrue(filter.moleculeQualifies(carbon(state)));
      assertEquals(state == 0, new SubstructureFilter(carbon(state)).moleculeQualifies(bare));
    }
    var oxy = new StereoMolecule();
    oxy.addAtom(8);
    oxy.setFragment(true);
    oxy.setAtomQueryFeature(0, 7L << cAtomQFOxidationStateShift, true);
    assertFalse(new SubstructureFilter(carbon(0)).moleculeQualifies(oxy));
  }
}
