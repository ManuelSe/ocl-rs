import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RecursiveHydrogenTest {
  private static final boolean PIN = true;

  private static StereoMolecule read(int mode, String text) throws Exception {
    var p = new SmilesParser(mode);
    p.setRandomSeed(356);
    var m = new StereoMolecule();
    p.parse(m, text);
    return m;
  }

  private static void hit(StereoMolecule q, String target, boolean expected) throws Exception {
    var direct = new SSSearcher();
    direct.setMol(new StereoMolecule(q), read(SMARTS_MODE_IS_SMILES, target));
    assertEquals(expected, direct.isFragmentInMolecule(), target);
    var indexed = new SSSearcherWithIndex();
    indexed.setFragment(new StereoMolecule(q), (long[]) null);
    indexed.setMolecule(read(SMARTS_MODE_IS_SMILES, target), (long[]) null);
    assertEquals(expected, indexed.isFragmentInMolecule(), target);
  }

  @Test
  void ringAmine() throws Exception {
    for (int mode : List.of(SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS))
      for (String form : List.of("[$([NH]1CC1)]", "[$([NH]%12CC%12)]")) {
        var q = read(mode, form);
        hit(q, "N1CC1", true);
        hit(q, "CN1CC1", PIN && mode == SMARTS_MODE_GUESS);
        hit(q, "CNC", false);
        hit(q, "C1CO1", false);
      }
  }

  @Test
  void nestedCounts() throws Exception {
    for (int mode : List.of(SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS)) {
      boolean lost = PIN && mode == SMARTS_MODE_GUESS;
      var root = read(mode, "[$([NH2])]");
      hit(root, "CN", !lost);
      hit(root, "NNC", !lost);
      hit(root, "N", false);
      hit(root, "CNC", false);
      var terminal = read(mode, "[$(C[NH2])]");
      hit(terminal, "CN", true);
      hit(terminal, "CNC", lost);
      hit(terminal, "CN(C)C", lost);
      hit(terminal, "NN.C", false);
    }
  }

  @Test
  void ordinaryAndLimits() throws Exception {
    var ordinary = read(SMARTS_MODE_GUESS, "[NH2]");
    assertFalse(ordinary.isFragment());
    assertEquals(Molecule.cAtomRadicalStateD, ordinary.getAtomRadical(0));
    assertThrows(Exception.class, () -> read(SMARTS_MODE_IS_SMILES, "[$([NH]1CC1)]"));
    // Characterize existing behavior outside representable exact counts.
    for (int mode : List.of(SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS)) {
      var top = read(mode, "[$([NH3+])]");
      hit(top, "C[NH3+]", mode == SMARTS_MODE_IS_SMARTS);
      hit(top, "[NH4+]", mode == SMARTS_MODE_IS_SMARTS);
      var option = read(mode | MODE_MAKE_HYDROGEN_EXPLICIT, "[$([NH2])]");
      assertEquals(mode == SMARTS_MODE_GUESS ? 3 : 1, option.getAllAtoms());
    }
  }
}
