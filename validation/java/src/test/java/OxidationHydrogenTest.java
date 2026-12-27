import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import org.junit.jupiter.api.Test;

class OxidationHydrogenTest {
  // oxidation-003. The pin ignores the charge of a free H ion and polarizes H-H.
  private static final boolean PIN = true;

  private static int hydrogen(StereoMolecule m, int mass) {
    int atom = m.addAtom(1);
    m.setAtomMass(atom, mass);
    return atom;
  }

  @Test
  void freeIonsAndPairs() {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP})
      for (int first : new int[] {0, 1, 2, 3}) {
        for (int charge : new int[] {-1, 0, 1}) {
          var m = new StereoMolecule();
          int a = hydrogen(m, first);
          m.setAtomCharge(a, charge);
          m.ensureHelperArrays(level);
          assertEquals(PIN ? 0 : charge, m.getOxidationState(a));
          assertEquals(charge, m.getAtomCharge(a));
        }
        for (int second : new int[] {0, 1, 2, 3}) {
          var m = new StereoMolecule();
          m.addBond(hydrogen(m, first), hydrogen(m, second), cBondTypeSingle);
          m.ensureHelperArrays(level);
          for (int i = 0; i < 2; i++) {
            assertEquals(1, m.getAllConnAtoms(i));
            assertEquals(1, m.getAtomicNo(m.getConnAtom(i, 0)));
            int observed = m.getAtomMass(i) != 0 && m.getAtomMass(1 - i) == 0 ? 0 : 1;
            assertEquals(PIN ? observed : 0, m.getOxidationState(i));
          }
        }
      }
  }

  @Test
  void unlikeElements() {
    for (int z : new int[] {5, 6, 7, 8, 9, 11, 14, 17})
      for (int mass : new int[] {0, 2, 3}) {
        var m = new StereoMolecule();
        m.addBond(m.addAtom(z), hydrogen(m, mass), cBondTypeSingle);
        m.ensureHelperArrays(cHelperRings);
        assertEquals(z == 5 || z == 11 || z == 14 ? -1 : 1, m.getOxidationState(1));
      }
  }
}
