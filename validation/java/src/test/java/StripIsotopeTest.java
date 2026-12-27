import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class StripIsotopeTest {
  private static final boolean PIN = true;

  @Test
  void heavyMass() {
    for (String s : new String[] {"[13CH4]", "[18OH2]", "[13CH3][C@H](C)F", "[15NH3]"}) {
      for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP}) {
        var m = new SmilesParser().parseMolecule(s);
        String isotope = m.getIDCode();
        assertTrue(m.stripIsotopInfo());
        assertFalse(m.stripIsotopInfo());
        m.ensureHelperArrays(level);
        for (int i = 0; i < m.getAllAtoms(); i++) assertTrue(m.isNaturalAbundance(i));
        var independent = new SmilesParser().parseMolecule(s);
        for (int i = 0; i < independent.getAllAtoms(); i++) independent.setAtomMass(i, 0);
        assertNotEquals(isotope, independent.getIDCode());
        assertEquals(independent.getIDCode(), new StereoMolecule(m).getIDCode());
        assertEquals(PIN, isotope.equals(m.getIDCode()));
        assertEquals(!PIN, independent.getIDCode().equals(m.getIDCode()));
      }
    }
  }

  @Test
  void hydrogenAndUncached() {
    for (String s : new String[] {"[2H]C", "[3H][13CH3]", "[2H][13CH2][3H]"}) {
      var m = new SmilesParser().parseMolecule(s);
      String isotope = m.getIDCode();
      assertTrue(m.stripIsotopInfo());
      assertNotEquals(isotope, m.getIDCode());
      assertEquals(1, m.getAtoms());
      assertEquals(new SmilesParser().parseMolecule("C").getIDCode(), m.getIDCode());
      assertFalse(m.stripIsotopInfo());
    }
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomMass(0, 13);
    assertTrue(m.stripIsotopInfo());
    assertEquals(new SmilesParser().parseMolecule("C").getIDCode(), m.getIDCode());
  }
}
