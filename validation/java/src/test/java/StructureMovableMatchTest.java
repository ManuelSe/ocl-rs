import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.getFragmentMatches;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import java.util.List;
import org.junit.jupiter.api.Test;

class StructureMovableMatchTest {
  private static final boolean PIN = true;

  private static Molecule3D query(boolean reverse) {
    var q = new Molecule3D();
    q.addAtom(reverse ? 8 : 7);
    q.addAtom(reverse ? 7 : 8);
    q.addBond(0, 1, cBondTypeSingle);
    q.ensureHelperArrays(cHelperNeighbours);
    return q;
  }

  private static Molecule3D target(boolean linked, int level) {
    var m = new Molecule3D();
    m.setAtomFlags(m.addAtom(7), LIGAND);
    m.setAtomFlags(m.addAtom(8), RIGID);
    m.setAtomFlags(m.addAtom(8), LIGAND);
    m.setAtomMass(1, 17);
    m.setAtomMass(2, 18);
    m.addBond(0, linked ? 2 : 1, cBondTypeSingle);
    m.ensureHelperArrays(level);
    return m;
  }

  @Test
  void swappedOxygens() {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP, cHelperAll})
      for (boolean reverse : List.of(false, true))
        for (boolean linked : List.of(false, true)) {
          var m = target(linked, level);
          int before = m.getHelperArrayStatus();
          var matches = getFragmentMatches(query(reverse), m);
          assertEquals((PIN ? !linked : linked) ? 1 : 0, matches.size());
          int mobile = PIN ? 1 : 2;
          assertEquals(18, m.getAtomMass(mobile));
          assertFalse(m.isAtomFlag(mobile, RIGID));
          assertEquals(PIN ? 0 : before, m.getHelperArrayStatus());
          // Stored endpoints remain authoritative even after invalidation of the neighbor table.
          assertEquals(linked ? mobile : 3 - mobile, m.getBondAtom(1, 0));
          if (!matches.isEmpty())
            assertArrayEquals(
                reverse ? new int[] {mobile, 0} : new int[] {0, mobile}, matches.getFirst());
        }
  }

  @Test
  void orderedControl() {
    for (boolean linked : List.of(false, true)) {
      var m = target(linked, cHelperNeighbours);
      m.reorderAtoms();
      m.ensureHelperArrays(cHelperCIP);
      var q = query(false);
      var hits = getFragmentMatches(q, m);
      assertEquals(linked ? 1 : 0, hits.size());
      if (linked) assertArrayEquals(new int[] {0, 1}, hits.getFirst());
      assertEquals(18, m.getAtomMass(1));
      assertTrue(m.isAtomFlag(2, RIGID));
      q.setAtomicNo(0, 6);
      q.ensureHelperArrays(cHelperNeighbours);
      assertEquals(linked ? 1 : 0, getFragmentMatches(q, m).size());
    }
  }

  @Test
  void candidateDomain() {
    var m = target(true, cHelperNeighbours);
    m.setAtomFlags(1, 0);
    var q = new Molecule3D();
    q.addAtom(8);
    q.ensureHelperArrays(cHelperNeighbours);
    var hits = getFragmentMatches(q, m);
    assertEquals(2, hits.size());
    assertArrayEquals(new int[] {1}, hits.get(0));
    assertArrayEquals(new int[] {2}, hits.get(1));
    m.setAtomFlags(1, LIGAND | RIGID);
    m.setAtomFlags(2, RIGID);
    m.ensureHelperArrays(cHelperNeighbours);
    assertTrue(getFragmentMatches(q, m).isEmpty());
    assertTrue(getFragmentMatches(q, new Molecule3D()).isEmpty());
  }
}
