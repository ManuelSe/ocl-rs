import static com.actelion.research.chem.RingCollection.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RingModeTest {
  private static RingCollection pyridine(int mode) {
    var m = new SmilesParser().parseMolecule("n1ccccc1");
    m.ensureHelperArrays(Molecule.cHelperRings);
    return new RingCollection(m, mode);
  }

  private static void members(RingCollection rings, boolean expected) {
    for (int i = 0; i < 6; i++) {
      assertEquals(expected, rings.isAromaticAtom(i));
      assertEquals(expected, rings.isHeteroAromaticAtom(i));
      assertEquals(expected, rings.isDelocalizedAtom(i));
      assertEquals(expected, rings.isAromaticBond(i));
      assertEquals(expected, rings.isHeteroAromaticBond(i));
      assertEquals(expected, rings.isDelocalizedBond(i));
      assertEquals(6, rings.getBondRingSize(i));
      assertEquals(6, rings.getAtomRingSize(i));
    }
  }

  @Test
  void withoutFlags() {
    for (int mode : new int[] {MODE_SMALL_RINGS_ONLY, MODE_SMALL_AND_LARGE_RINGS}) {
      var rings = pyridine(mode);
      members(rings, false);
      assertThrows(NullPointerException.class, () -> rings.isAromatic(0));
      assertThrows(NullPointerException.class, () -> rings.isDelocalized(0));
    }
  }

  @Test
  void withFlags() {
    for (int mode :
        new int[] {MODE_SMALL_RINGS_AND_AROMATICITY, MODE_SMALL_AND_LARGE_RINGS_AND_AROMATICITY}) {
      var rings = pyridine(mode);
      members(rings, true);
      assertTrue(rings.isAromatic(0));
      assertTrue(rings.isDelocalized(0));
    }
  }
}
