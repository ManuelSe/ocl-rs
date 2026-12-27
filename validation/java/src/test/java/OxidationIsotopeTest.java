import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class OxidationIsotopeTest {
  // oxidation-002. Retained H participates in both the H count and neighbor loop.
  private static final boolean PIN = true;

  private static boolean matches(StereoMolecule m, int z, int oxidation) {
    var q = new StereoMolecule();
    q.addAtom(z);
    q.setFragment(true);
    q.setAtomQueryFeature(
        0, (long) (oxidation + cAtomQFOxidationStateOffset) << cAtomQFOxidationStateShift, true);
    var search = new SSSearcher();
    search.setMol(q, m);
    return search.isFragmentInMolecule();
  }

  @Test
  void retainedHydrogen() {
    for (int level : new int[] {cHelperRings, cHelperParities, cHelperCIP, cHelperAll})
      for (int z : new int[] {6, 7, 8, 14, 15}) {
        int valence =
            switch (z) {
              case 6, 14 -> 4;
              case 7, 15 -> 3;
              default -> 2;
            };
        int expected = z == 15 ? 0 : z == 14 ? 4 : -valence;
        for (int retained = 1; retained <= valence; retained++)
          for (int mass : new int[] {1, 2, 3, -1}) {
            var m = new StereoMolecule();
            m.addAtom(z);
            for (int i = 0; i < retained; i++) {
              int h = m.addAtom(1);
              if (mass < 0) m.setAtomCustomLabel(h, "tag");
              else m.setAtomMass(h, mass);
              m.addBond(0, h, cBondTypeSingle);
            }
            m.ensureHelperArrays(level);
            assertEquals(retained, m.getConnAtoms(0));
            assertEquals(valence - retained, m.getPlainHydrogens(0));
            assertEquals(valence, m.getAllHydrogens(0));
            int extra = (z == 14 || z == 15) ? retained : -retained;
            int actual = m.getOxidationState(0);
            assertEquals(PIN ? expected + extra : expected, actual);
            for (int h = 1; h <= retained; h++) {
              assertEquals(z == 14 ? -1 : 1, m.getOxidationState(h));
              if (mass > 0) assertEquals(mass, m.getAtomMass(h));
              else assertEquals("tag", m.getAtomCustomLabel(h));
            }
            if (z != 15) assertEquals(PIN ? extra : 0, actual + valence * (z == 14 ? -1 : 1));
          }
      }
    for (String s : new String[] {"[2H]O[2H]", "[3H]O[2H]"}) {
      var m = new SmilesParser().parseMolecule(s);
      m.ensureHelperArrays(cHelperRings);
      assertEquals(PIN ? -4 : -2, m.getOxidationState(1));
      assertEquals(!PIN, matches(m, 8, -2));
      assertEquals(PIN, matches(m, 8, -4));
    }
    // Even an unlabelled terminal hydrogen is retained on a metal.
    var hydride = new StereoMolecule();
    hydride.addBond(hydride.addAtom(11), hydride.addAtom(1), cBondTypeSingle);
    hydride.ensureHelperArrays(cHelperRings);
    assertEquals(1, hydride.getConnAtoms(0));
    assertEquals(PIN ? 2 : 1, hydride.getOxidationState(0));
    assertEquals(-1, hydride.getOxidationState(1));
  }

  @Test
  void ordinaryWater() {
    for (String s : new String[] {"O", "[H]O", "[H]O[H]"}) {
      var m = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule(s);
      m.ensureHelperArrays(cHelperRings);
      assertEquals(0, m.getConnAtoms(0));
      assertEquals(2, m.getAllHydrogens(0));
      assertEquals(2, m.getPlainHydrogens(0));
      assertEquals(-2, m.getOxidationState(0));
      assertTrue(matches(m, 8, -2));
      assertFalse(matches(m, 8, -4));
    }
  }
}
