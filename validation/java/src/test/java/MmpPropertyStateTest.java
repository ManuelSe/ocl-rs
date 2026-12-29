import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mmp.MMPPropertyCalculator;
import com.actelion.research.chem.prediction.MolecularPropertyHelper;
import com.actelion.research.chem.prediction.PropertyCalculator;
import org.junit.jupiter.api.Test;

class MmpPropertyStateTest {
  private static final boolean PIN = true;

  private static StereoMolecule alcohol(boolean explicit) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    if (explicit) m.addBond(1, m.addAtom(1), Molecule.cBondTypeSingle);
    return m;
  }

  private static int donors(StereoMolecule m) {
    return (int)
        MolecularPropertyHelper.calculateProperty(
            m, MolecularPropertyHelper.MOLECULAR_PROPERTY_HDONORS);
  }

  @Test
  void edited() {
    for (int path = 0; path < 3; path++) {
      StereoMolecule m = new StereoMolecule(1, 1);
      m.addAtom(6);
      PropertyCalculator pc = new PropertyCalculator(m);
      assertEquals(0, pc.getDonorCount());
      m.addBond(0, m.addAtom(8), Molecule.cBondTypeSingle);
      final int api = path;
      java.util.function.IntSupplier donorCount =
          () ->
              api == 0
                  ? pc.getDonorCount()
                  : api == 1
                      ? donors(m)
                      : Integer.parseInt(
                          new MMPPropertyCalculator().getCalculatedValue("donors", m));
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, donorCount::getAsInt);
      else assertEquals(1, donorCount.getAsInt());
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      assertEquals(1, donorCount.getAsInt());
    }
  }

  @Test
  void fresh() {
    for (boolean explicit : new boolean[] {true, false}) {
      MMPPropertyCalculator c = new MMPPropertyCalculator();
      assertEquals(PIN ? "0" : "2", c.getCalculatedValue("heavy atoms", alcohol(explicit)));
      if (PIN) {
        assertThrows(
            NullPointerException.class, () -> c.getCalculatedValue("donors", alcohol(explicit)));
        assertThrows(NullPointerException.class, () -> donors(alcohol(explicit)));
      } else {
        assertEquals("1", c.getCalculatedValue("donors", alcohol(explicit)));
        assertEquals(1, donors(alcohol(explicit)));
      }
    }
  }

  @Test
  void prepared() {
    for (int level :
        new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
      StereoMolecule m = alcohol(true);
      m.ensureHelperArrays(level);
      MMPPropertyCalculator c = new MMPPropertyCalculator();
      assertEquals("1", c.getCalculatedValue("Donors", m, 17));
      assertEquals("Donors", c.getShortDisplayedPropertyName());
      assertEquals("Donors", c.getLongDisplayedPropertyName());
      assertEquals(17, c.getCalculatedPropertyAttributeIndex());
      assertEquals("2", c.getCalculatedValue("heavy_atoms", m));
      assertEquals("Heavy atoms", c.getShortDisplayedPropertyName());
      assertEquals(-1, c.getCalculatedPropertyAttributeIndex());
      assertEquals(1, donors(m));
      assertEquals(1, new PropertyCalculator(m).getDonorCount());
      assertEquals(3, m.getAllAtoms());
    }
  }

  @Test
  void donorChemistry() {
    for (String s : new String[] {"COC", "CC(=O)C", "CN", "NCCO"}) {
      StereoMolecule m = new SmilesParser().parseMolecule(s);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      int expected = s.equals("NCCO") ? 2 : s.equals("CN") ? 1 : 0;
      assertEquals(expected, donors(m));
      assertEquals(expected, new PropertyCalculator(m).getDonorCount());
      assertEquals("" + expected, new MMPPropertyCalculator().getCalculatedValue("donors", m));
    }
  }
}
