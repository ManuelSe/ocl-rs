import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class MolfileParityTest {
  // molfile-001. A plain H displaces one of two tied F neighbors during pro-parity ranking.
  private static final boolean PIN = true;

  private static final String INPUT =
      """
      HP(F)2=CHCl
        synthetic

        6  5  0  0  1  0            999 V2000
          0.0000    0.0000    0.0000 P   0  0
          2.0000    0.0000    0.0000 C   0  0
         -1.0000   -1.0000    0.0000 F   0  0
         -1.0000    1.0000    0.0000 F   0  0
          3.0000   -1.0000    0.0000 Cl  0  0
         -1.0000    0.0000    0.0000 H   0  0
        1  2  2  0
        1  3  1  0
        1  4  1  0
        2  5  1  0
        1  6  1  0
      M  END
      """;

  private static StereoMolecule graph(int center, boolean explicit, boolean flip) {
    int[][] positions = {{0, 0}, {2, 0}, {-1, 1}, {-1, -1}, {3, flip ? -1 : 1}, {-1, 0}};
    int[] z = {center, 6, 9, 9, 17, 1};
    var m = new StereoMolecule();
    for (int i = 0; i < (explicit ? 6 : 5); i++) {
      int a = m.addAtom(z[i]);
      m.setAtomX(a, positions[i][0]);
      m.setAtomY(a, positions[i][1]);
    }
    m.addBond(0, 1, cBondTypeDouble);
    m.addBond(0, 2, cBondTypeSingle);
    m.addBond(0, 3, cBondTypeSingle);
    m.addBond(1, 4, cBondTypeSingle);
    if (explicit) m.addBond(0, 5, cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static void checkFailure(Runnable action) {
    var error = assertThrows(ArrayIndexOutOfBoundsException.class, action::run);
    assertEquals("canCalcEZParity", error.getStackTrace()[0].getMethodName());
  }

  private static String checkPhosphorus(StereoMolecule m) throws Exception {
    assertNotNull(m);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(6, m.getAllAtoms());
    assertEquals(5, m.getAllBonds());
    assertEquals(5, m.getAtoms());
    assertEquals(1, m.getAtomicNo(5));
    assertEquals(5, m.getOccupiedValence(0));
    assertEquals(5, m.getMaxValence(0));
    assertEquals(cBondParityNone, m.getBondParity(0));
    assertEquals(cBondCIPParityNone, m.getBondCIPParity(0));
    m.validate();
    return m.getIDCode();
  }

  @Test
  void tiedLigands() throws Exception {
    String implicit = graph(15, false, false).getIDCode();
    for (String input : List.of(INPUT, INPUT.replace("  1  2  2  0", "  2  1  2  0")))
      for (int mode : List.of(0, MolfileParser.MODE_KEEP_HYDROGEN_MAP)) {
        var parser = new MolfileParser(mode);
        var m = new StereoMolecule();
        if (PIN) {
          checkFailure(() -> parser.parse(m, input));
          checkFailure(() -> new MolfileParser(mode).getCompactMolecule(input));
        } else {
          assertTrue(parser.parse(m, input));
          assertEquals(implicit, checkPhosphorus(m));
          assertEquals(
              implicit, checkPhosphorus(new MolfileParser(mode).getCompactMolecule(input)));
        }
      }
    for (int helper :
        List.of(
            cHelperParities,
            cHelperCIP,
            cHelperSymmetrySimple,
            cHelperSymmetryStereoHeterotopicity,
            cHelperAll)) {
      var m = graph(15, true, false);
      assertEquals(3, m.getConnAtoms(0));
      assertEquals(4, m.getAllConnAtoms(0));
      assertEquals(5, m.getOccupiedValence(0));
      if (PIN) checkFailure(() -> m.ensureHelperArrays(helper));
      else {
        m.ensureHelperArrays(helper);
        assertEquals(implicit, checkPhosphorus(m));
      }
    }
  }

  @Test
  void controls() throws Exception {
    // The two identical F groups preclude an E/Z distinction.
    var implicit = graph(15, false, false);
    assertEquals(1, implicit.getImplicitHydrogens(0));
    assertEquals(implicit.getIDCode(), checkPhosphorus(graph(15, true, true)));
    var deuterated = graph(15, true, false);
    deuterated.setAtomMass(5, 2);
    deuterated.ensureHelperArrays(cHelperCIP);
    assertEquals(6, deuterated.getAtoms());
    assertEquals(cBondParityNone, deuterated.getBondParity(0));
    assertNotEquals(implicit.getIDCode(), deuterated.getIDCode());

    // Replacing the lower F with Br makes the two geometries distinguishable.
    for (boolean flip : List.of(false, true)) {
      var alkene = graph(6, false, flip);
      alkene.setAtomicNo(3, 35);
      alkene.ensureHelperArrays(cHelperCIP);
      assertEquals(flip ? cBondCIPParityZorM : cBondCIPParityEorP, alkene.getBondCIPParity(0));
      var a = graph(15, false, flip);
      var b = graph(15, true, flip);
      a.setAtomicNo(3, 35);
      b.setAtomicNo(3, 35);
      assertEquals(a.getIDCode(), b.getIDCode());
    }
    // Successful parsing does not imply acceptable valence.
    var overfull = graph(6, true, true);
    assertEquals(5, overfull.getOccupiedValence(0));
    assertEquals(4, overfull.getMaxValence(0));
    assertThrowsExactly(Exception.class, overfull::validate);
  }
}
