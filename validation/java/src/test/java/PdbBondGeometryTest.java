import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbBondGeometryTest {
  // Distances in angstroms. Rotate the pair into the x-z plane and translate it.
  private static Molecule3D pair(double r) {
    var m = new Molecule3D();
    for (int i = 0; i < 2; i++) {
      int a = m.addAtom(6);
      m.setAtomX(a, 2 + 0.6 * r * i);
      m.setAtomY(a, 4);
      m.setAtomZ(a, -1 + 0.8 * r * i);
    }
    return m;
  }

  @Test
  @SuppressWarnings("deprecation")
  void distanceAndOrder() throws Exception {
    for (double r : new double[] {1.54, 1.34, 3.6}) {
      var supplied = pair(r);
      BondsCalculator.createBonds(supplied, false, null);
      assertEquals(r > 3 ? 0 : 1, supplied.getAllBonds());
      var automatic = pair(r);
      new BondOrderCalculator(automatic).calculateBondOrders();
      assertEquals(supplied.getAllBonds(), automatic.getAllBonds());
      if (r > 3) continue;
      int expected = r < 1.4 ? 2 : 1;
      assertEquals(expected, automatic.getBondOrder(0));
      BondsCalculator.calculateBondOrders(supplied, false);
      // Legacy two-terminal-atom heuristic. Record its departure from the short-pair expectation.
      assertEquals(1, supplied.getBondOrder(0));
      assertEquals(r < 1.4, supplied.getBondOrder(0) != expected);
    }
  }

  @Test
  @SuppressWarnings("unchecked")
  void aromaticRingMask() {
    for (boolean explicit : new boolean[] {false, true})
      for (boolean whole : new boolean[] {false, true}) {
        var m = new SmilesParser().parseMolecule("C1CCCCC1");
        m.ensureHelperArrays(Molecule.cHelperRings);
        Set<Integer> atoms = Set.of(0, 1, 2, 3, 4, 5);
        Set<Integer> bonds = whole ? atoms : Set.of(0, 1, 2, 3, 4);
        if (explicit) {
          var rings = m.getRingSetSimple();
          assertEquals(1, rings.getSize());
          ArrayList<Integer>[] membership = (ArrayList<Integer>[]) new ArrayList<?>[6];
          for (int i = 0; i < 6; i++) membership[i] = new ArrayList<>(List.of(0));
          assertTrue(BondsCalculator.aromatize(m, membership, rings, atoms, bonds));
        } else assertTrue(BondsCalculator.aromatize(m, atoms, bonds));
        m.ensureHelperArrays(Molecule.cHelperRings);
        for (int i = 0; i < 6; i++) {
          assertEquals(whole, m.isAromaticAtom(i));
          assertEquals(whole ? 1 : 0, m.getAtomPi(i));
        }
      }
  }
}
