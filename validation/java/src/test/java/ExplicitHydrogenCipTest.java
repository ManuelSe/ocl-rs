import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ExplicitHydrogenCipTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;

  private static StereoMolecule from(String text, boolean keep) {
    var p = new SmilesParser(keep ? SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT : 0);
    p.setRandomSeed(42);
    var m = p.parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  // The four neighbours in these non-root @ examples have relative
  // priorities 2,4,1,3 or 3,4,2,1. Both are odd permutations.
  private static void mirrorPair(String text) {
    Set<String> ids = new HashSet<>();
    for (int expected : new int[] {R, S}) {
      String input = expected == R ? text : text.replace("@", "@@");
      var implicit = from(input, false);
      var explicit = from(input, true);
      assertEquals(3, implicit.getAllConnAtoms(1));
      assertEquals(4, explicit.getAllConnAtoms(1));
      assertEquals(1, implicit.getImplicitHydrogens(1));
      assertEquals(0, explicit.getImplicitHydrogens(1));
      assertEquals(expected, implicit.getAtomCIPParity(1));
      assertEquals(implicit.getIDCode(), explicit.getIDCode());
      assertTrue(ids.add(explicit.getIDCode()));
      assertEquals(expected, explicit.getAtomCIPParity(1), input);
    }
  }

  @Test
  void explicitDeuterium() {
    mirrorPair("F[C@H](Cl)[2H]");
    mirrorPair("F[C@]([H])(Cl)[2H]");
  }

  @Test
  void tritium() {
    mirrorPair("F[C@H](Cl)[3H]");
    mirrorPair("[2H][C@H]([3H])F");
  }

  @Test
  void otherCentres() {
    mirrorPair("F[Si@H](Cl)[2H]");
    mirrorPair("F[P@H+](Cl)[2H].[Cl-]");
    assertEquals(R, from("F[B@H-](Cl)[2H].[Na+]", true).getAtomCIPParity(1));
  }

  @Test
  void isotopeControls() {
    // T outranks D, and neither atom is moved into the plain-H tail.
    var both = from("F[C@]([3H])(Cl)[2H]", true);
    assertEquals(both.getAllAtoms(), both.getAtoms());
    assertEquals(S, both.getAtomCIPParity(1));
    assertEquals(cAtomParityNone, from("FC([H])(Cl)[H]", true).getAtomParity(1));
    assertEquals(R, from("F[C@H](Cl)Br", true).getAtomCIPParity(1));
  }

  @Test
  void alkeneControls() {
    // D > H and F > H. Matching slashes put D and F on opposite sides.
    for (boolean keep : new boolean[] {false, true}) {
      for (String slash : List.of("/", "\\")) {
        var m = from("[2H]/C([H])=C" + slash + "F", keep);
        int found = 0;
        for (int b = 0; b < m.getBonds(); b++)
          if (m.getBondOrder(b) == 2) {
            found++;
            assertEquals(
                slash.equals("/") ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(b));
          }
        assertEquals(1, found);
      }
    }
  }

  @Test
  void geometricOrder() {
    // Vertices in Cl, F, D (or T), H priority order. Subtracting the
    // fourth gives determinant +16. Reflection in the xy plane gives -16.
    int[][] v = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
    Set<String> ids = new HashSet<>();
    for (int mass : new int[] {2, 3})
      for (int sign : new int[] {1, -1})
        for (int order = 0; order < 24; order++) {
          var m = new StereoMolecule();
          m.addAtom(6);
          int code = order;
          var pending = new ArrayList<>(List.of(0, 1, 2, 3));
          for (int i = 4; i > 0; i--) {
            int k = pending.remove(code % i);
            code /= i;
            int a = m.addAtom(new int[] {17, 9, 1, 1}[k]);
            if (k == 2) m.setAtomMass(a, mass);
            m.setAtomX(a, v[k][0]);
            m.setAtomY(a, v[k][1]);
            m.setAtomZ(a, sign * v[k][2]);
            m.addBond(0, a, cBondTypeSingle);
          }
          m.ensureHelperArrays(cHelperNeighbours);
          assertEquals(4, m.getAtoms());
          assertEquals(5, m.getAllAtoms());
          assertEquals(1, m.getAtomicNo(4));
          assertEquals(0, m.getAtomMass(4));
          m.ensureHelperArrays(cHelperAll);
          assertEquals(sign == 1 ? S : R, m.getAtomCIPParity(0));
          assertEquals(order == 0, ids.add(m.getIDCode()));
        }
    assertEquals(4, ids.size());
  }
}
