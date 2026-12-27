import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class SmartsHydrogenTest {
  private static final boolean PIN = true;
  private static final long ONE = cAtomQFNot0Hydrogen;
  private static final long TWO = ONE | cAtomQFNot1Hydrogen;
  private static final long THREE = TWO | cAtomQFNot2Hydrogen;

  private static StereoMolecule query(SmilesParser p, String text) throws Exception {
    var q = new StereoMolecule();
    p.parse(q, text);
    assertTrue(p.isSmarts(), text);
    assertTrue(q.isFragment(), text);
    return q;
  }

  private static boolean matches(StereoMolecule q, String target) throws Exception {
    var t = new StereoMolecule();
    new SmilesParser().parse(t, target);
    var s = new SSSearcher();
    s.setMol(q, t);
    return s.isFragmentInMolecule();
  }

  private static void minima(SmilesParser p, boolean missing) throws Exception {
    for (String form : List.of("[#8][H]", "[H][#8]")) {
      var oxygen = query(p, form);
      assertEquals(1, oxygen.getAllAtoms());
      assertEquals(missing ? 0L : ONE, oxygen.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      assertTrue(matches(oxygen, "O"));
      assertTrue(matches(oxygen, "CO"));
      assertEquals(missing, matches(oxygen, "COC"));
      assertEquals(missing, matches(oxygen, "C=O"));
      assertFalse(matches(oxygen, "N"));
    }
    for (String form : List.of("[H][#7][H]", "[#7]([H])[H]")) {
      var nitrogen = query(p, form);
      assertEquals(1, nitrogen.getAllAtoms());
      assertEquals(missing ? 0L : TWO, nitrogen.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      assertTrue(matches(nitrogen, "N"));
      assertTrue(matches(nitrogen, "CN"));
      assertEquals(missing, matches(nitrogen, "CNC"));
      assertEquals(missing, matches(nitrogen, "CN(C)C"));
      assertFalse(matches(nitrogen, "O"));
    }
    var carbon = query(p, "[#6]([H])([H])[H]");
    assertEquals(missing ? 0L : THREE, carbon.getAtomQueryFeatures(0) & cAtomQFHydrogen);
    assertTrue(matches(carbon, "C"));
    assertTrue(matches(carbon, "CC"));
    assertEquals(missing, matches(carbon, "C1CC1"));
    assertEquals(missing, matches(carbon, "C=C"));
  }

  @Test
  void attachedHydrogen() throws Exception {
    var p = new SmilesParser(SMARTS_MODE_GUESS);
    minima(p, PIN);
    for (String form : List.of("[O]([H])~[C]", "[C]~[O][H]")) {
      var q = query(p, form);
      assertTrue(matches(q, "CO"));
      assertEquals(PIN, matches(q, "COC"));
      assertFalse(matches(q, "O"));
    }
    var chlorine = query(p, "[Cl,#17][H]");
    assertTrue(matches(chlorine, "Cl"));
    assertEquals(PIN, matches(chlorine, "CCl"));
    var exclusion = query(p, "[!N][H]");
    assertTrue(matches(exclusion, "O"));
    assertEquals(PIN, matches(exclusion, "O=O"));
  }

  @Test
  void forcedMode() throws Exception {
    minima(new SmilesParser(SMARTS_MODE_IS_SMARTS), false);
  }

  @Test
  void bracketCounts() throws Exception {
    for (int mode : new int[] {SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS}) {
      var p = new SmilesParser(mode);
      var any = query(p, "[#8]");
      for (String target : List.of("COC", "CO", "O")) assertTrue(matches(any, target));
      String[] targets = {"COC", "CO", "O"};
      for (int count = 0; count < 3; count++) {
        var exact = query(p, "[#8H" + count + "]");
        for (int i = 0; i < 3; i++) assertEquals(i == count, matches(exact, targets[i]));
      }
    }
  }

  @Test
  void explicitAndIsotopic() throws Exception {
    for (int mode : new int[] {SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS}) {
      minima(new SmilesParser(mode | MODE_MAKE_HYDROGEN_EXPLICIT), false);
      for (int mass : new int[] {2, 3}) {
        var q = query(new SmilesParser(mode), "[#8][" + mass + "H]");
        assertEquals(2, q.getAllAtoms());
        assertEquals(1, q.getAtomicNo(1));
        assertEquals(mass, q.getAtomMass(1));
        assertEquals(0L, q.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      }
    }
    var p = new SmilesParser(SMARTS_MODE_GUESS);
    query(p, "[#8][H]");
    for (String ordinary : List.of("[O][H]", "[NH4+]", "[13CH3]O", "COC")) {
      var m = new StereoMolecule();
      p.parse(m, ordinary);
      assertFalse(p.isSmarts());
      assertFalse(m.isFragment());
      assertEquals(new SmilesParser().parseMolecule(ordinary).getIDCode(), m.getIDCode());
    }
  }

  // Compatibility observations only. A lower bound of four cannot be expressed by 0,1,2,3+.
  @Test
  void fourHydrogens() throws Exception {
    String methane = "[#6]([H])([H])([H])[H]";
    var guess = query(new SmilesParser(SMARTS_MODE_GUESS), methane);
    var forced = query(new SmilesParser(SMARTS_MODE_IS_SMARTS), methane);
    assertEquals(0L, guess.getAtomQueryFeatures(0) & cAtomQFHydrogen);
    assertEquals(cAtomQFHydrogen, forced.getAtomQueryFeatures(0) & cAtomQFHydrogen);
    assertTrue(matches(guess, "C"));
    assertTrue(matches(guess, "CC")); // existing false positive
    assertFalse(matches(forced, "C")); // existing false negative
    assertFalse(matches(forced, "CC"));
  }
}
