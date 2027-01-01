import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class ThirdSphereTest {
  private static String verify(String marker, String first, String second, int label) {
    String text = "Cl[C" + marker + "](F)(" + first + ")" + second;
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(label, m.getAtomCIPParity(1), text);
    String id = m.getIDCode();
    int root = m.getCanonizer().getGraphIndexes()[1];
    var copy = new IDCodeParser().getCompactMolecule(id);
    copy.ensureHelperArrays(cHelperCIP);
    assertEquals(label, copy.getAtomCIPParity(root), text);
    return id;
  }

  private static void compare(String high, String low) {
    String a = verify("@", high, low, cAtomCIPParitySorP);
    assertEquals(a, verify("@@", low, high, cAtomCIPParitySorP));
    String b = verify("@@", high, low, cAtomCIPParityRorM);
    assertEquals(b, verify("@", low, high, cAtomCIPParityRorM));
    assertNotEquals(a, b);
  }

  @Test
  void higherParentFirst() {
    // O,C,H tie. Children of O decide before any children of C.
    var example = new SmilesParser().parseMolecule("Cl[C@](F)(C(OC)C)C(O)C(F)(F)F");
    example.ensureHelperArrays(cHelperCIP);
    assertEquals(cAtomCIPParitySorP, example.getAtomCIPParity(1));
    for (String x : List.of("F", "Cl", "Br", "I")) {
      String tail = "C(" + x + ")(" + x + ")" + x;
      compare("C(OC)C", "C(O)" + tail);
      compare("C(C)OC", "C(" + tail + ")O");
    }
  }

  @Test
  void sameParentPriority() {
    // Both oxygen branches tie. Compare the children of the two carbons.
    compare("C(O)C(F)F", "C(O)CF");
    compare("C(OC)CCl", "C(OC)C(F)F");
    // Equivalent carbon parents within each arm must be sorted first.
    compare("C(CCl)C", "C(CF)CF");
    compare("C(C)CCl", "C(CF)CF");
  }
}
