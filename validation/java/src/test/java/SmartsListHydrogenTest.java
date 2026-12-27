import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class SmartsListHydrogenTest {
  private static final boolean PIN = true;

  private static boolean matches(StereoMolecule query, String target) {
    SSSearcher s = new SSSearcher();
    s.setMol(query, new SmilesParser().parseMolecule(target));
    return s.isFragmentInMolecule();
  }

  private static void examples(int mode, boolean detected) throws Exception {
    record Case(String atom, List<String> withH, List<String> withoutH) {}
    for (Case c : List.of(
        new Case("[O,O]", List.of("CO", "O", "OC(=O)O"), List.of("COC", "C=O", "O=O")),
        new Case("[n,N]", List.of("CN", "CNC"), List.of("CN(C)C", "CC#N")))) {
      for (String pattern : List.of(c.atom + "[H]", "[H]" + c.atom)) {
        StereoMolecule q = new StereoMolecule();
        new SmilesParser(mode).parse(q, pattern);
        for (String positive : c.withH) assertEquals(detected, matches(q, positive), pattern);
        for (String negative : c.withoutH) assertFalse(matches(q, negative), pattern);
      }
    }
  }

  @Test
  void automatic() throws Exception {
    examples(SmilesParser.SMARTS_MODE_GUESS, !PIN);
  }

  @Test
  void forced() throws Exception {
    examples(SmilesParser.SMARTS_MODE_IS_SMARTS, true);
  }
}
