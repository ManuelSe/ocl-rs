import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MappingReadinessTest {
  private static final boolean PIN = true;

  private static StereoMolecule carbon(int label) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomMapNo(0, label, false);
    return m;
  }

  private static Reaction pair(int left, int right) {
    var r = new Reaction();
    r.addReactant(carbon(left));
    r.addProduct(carbon(right));
    return r;
  }

  private static void prepare(Reaction r, int level) {
    for (int i = 0; i < r.getMolecules(); i++) r.getMolecule(i).ensureHelperArrays(level);
  }

  private static void cold(Reaction r) {
    assertEquals(!PIN, r.isMapped());
    prepare(r, Molecule.cHelperNeighbours);
    assertTrue(r.isMapped());
  }

  @Test
  void coldParticipants() throws Exception {
    for (int ready : new int[] {0, 1, 2}) {
      var r = pair(7, 7);
      if (ready != 0) r.getMolecule(ready - 1).ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(7, r.getHighestMapNo());
      cold(r);
    }
    var parsed = new SmilesParser().parseReaction("[CH3:9][OH:4]>>[CH2:9]=[O:4]");
    assertTrue(parsed.isMapped());
    cold(new Reaction(parsed));
    cold(parsed.getMergedCopy());
    var reactor = new Reactor(parsed, Reactor.MODE_FULLY_MAP_REACTIONS, 1);
    assertTrue(reactor.setReactant(0, new SmilesParser().parseMolecule("CCO")));
    cold(reactor.getFullyMappedReactions()[0]);
    for (int side = 0; side < 2; side++) {
      // Append an unpaired oxygen before the first maximum-map lookup.
      var r = pair(2, 2);
      prepare(r, Molecule.cHelperNeighbours);
      var m = r.getMolecule(side);
      int added = m.addAtom(8);
      m.addBond(0, added, Molecule.cBondTypeSingle);
      m.setAtomMapNo(added, 4, false);
      assertEquals(4, r.getHighestMapNo());
      assertEquals(PIN, r.isMapped());
      prepare(r, Molecule.cHelperNeighbours);
      assertFalse(r.isMapped());
    }
  }

  @Test
  void preparedMaps() {
    for (int level :
        new int[] {
          Molecule.cHelperNeighbours,
          Molecule.cHelperRings,
          Molecule.cHelperParities,
          Molecule.cHelperCIP
        }) {
      for (int l : new int[] {0, 1, 8, 19})
        for (int r : new int[] {0, 1, 8, 19}) {
          var x = pair(l, r);
          prepare(x, level);
          assertEquals(l != 0 && l == r, x.isMapped());
          assertEquals(Math.max(l, r), x.getHighestMapNo());
          assertEquals(l, x.getReactant(0).getAtomMapNo(0));
          assertEquals(r, x.getProduct(0).getAtomMapNo(0));
        }
    }
  }

  private static StereoMolecule chain(int mask, boolean reverse) {
    var m = new StereoMolecule();
    for (int i = 0; i < 4; i++) {
      int j = reverse ? 3 - i : i;
      int a = m.addAtom(j == 3 ? 8 : 6);
      if ((mask & (1 << j)) != 0) m.setAtomMapNo(a, 3 * j + 2, reverse);
      if (a > 0) m.addBond(a - 1, a, Molecule.cBondTypeSingle);
    }
    return m;
  }

  @Test
  void coverageSubsets() {
    // Any nonempty common subset is enough. Labels are sparse and product atom order is reversed.
    for (int left = 0; left < 16; left++)
      for (int right = 0; right < 16; right++) {
        var a = chain(left, false);
        var b = chain(right, true);
        var r = new Reaction(new StereoMolecule[] {a, b}, 1);
        prepare(r, Molecule.cHelperNeighbours);
        assertEquals(left != 0 && left == right, r.isMapped());
        int[] member = new int[12], atom = new int[12];
        r.assignReactantAtomsToMapNos(member, atom);
        for (int i = 0; i < 4; i++) assertEquals((left & (1 << i)) == 0 ? -1 : i, atom[3 * i + 2]);
        r.assignProductAtomsToMapNos(member, atom);
        for (int i = 0; i < 4; i++)
          assertEquals((right & (1 << i)) == 0 ? -1 : 3 - i, atom[3 * i + 2]);
      }
  }

  @Test
  void duplicateAndExcluded() {
    assertFalse(new Reaction().isMapped());
    for (int side = 0; side < 2; side++) {
      var duplicate = pair(3, 3);
      if (side == 0) duplicate.addReactant(carbon(3));
      else duplicate.addProduct(carbon(3));
      prepare(duplicate, Molecule.cHelperNeighbours);
      assertFalse(duplicate.isMapped());
      var failure = assertThrowsExactly(Exception.class, duplicate::validateMapping);
      assertEquals(
          "Duplicate mapping no in " + (side == 0 ? "reactants" : "products") + ": 3",
          failure.getMessage());
      var excluded = pair(3, 3);
      var x = excluded.getMolecule(side);
      x.setFragment(true);
      prepare(excluded, Molecule.cHelperNeighbours);
      assertTrue(excluded.isMapped());
      x.setAtomQueryFeature(0, Molecule.cAtomQFExcludeGroup, true);
      prepare(excluded, Molecule.cHelperNeighbours);
      assertFalse(excluded.isMapped());
    }
    var spectator = pair(3, 3);
    spectator.addCatalyst(carbon(3));
    prepare(spectator, Molecule.cHelperNeighbours);
    assertTrue(spectator.isMapped());
  }

  @Test
  void hydrogenBoundary() {
    for (int mass : new int[] {0, 2, 3}) {
      var r = new Reaction();
      for (int i = 0; i < 2; i++) {
        var m = new StereoMolecule();
        int h = m.addAtom(1);
        int c = m.addAtom(6);
        m.setAtomMapNo(h, 11, i == 1);
        m.setAtomMass(h, mass);
        m.addBond(h, c, Molecule.cBondTypeSingle);
        if (i == 0) r.addReactant(m);
        else r.addProduct(m);
      }
      prepare(r, Molecule.cHelperNeighbours);
      assertEquals(mass != 0, r.isMapped());
      for (int i = 0; i < 2; i++) {
        var m = r.getMolecule(i);
        assertEquals(mass == 0 ? 1 : 2, m.getAtoms());
        assertEquals(2, m.getAllAtoms());
        int h = m.getAtomicNo(0) == 1 ? 0 : 1;
        assertEquals(11, m.getAtomMapNo(h));
        assertEquals(mass, m.getAtomMass(h));
      }
    }
  }
}
