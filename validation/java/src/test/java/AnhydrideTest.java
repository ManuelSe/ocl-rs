import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFunctionalGroups;
import com.actelion.research.chem.reaction.FunctionalGroupClassifier;
import org.junit.jupiter.api.Test;

class AnhydrideTest {
  private static final boolean PIN = true;

  static void check(String text, int id, int bridge, int other) {
    for (int level :
        new int[] {
          0,
          cHelperNeighbours,
          cHelperRings,
          cHelperParities,
          cHelperCIP,
          cHelperSymmetryStereoHeterotopicity
        }) {
      for (boolean reverse : new boolean[] {false, true}) {
        var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(text);
        if (reverse) {
          int n = m.getAllAtoms();
          for (int i = 0; i < n / 2; i++) m.swapAtoms(i, n - 1 - i);
        }
        if (level != 0) m.ensureHelperArrays(level);
        var counter = new FunctionalGroupClassifier(m);
        var groups = counter.getFunctionGroupCountMap();
        assertEquals(bridge, groups.getOrDefault(id, 0), text);
        assertEquals(other, groups.getOrDefault(id + 4, 0), text);
        var h = new DescriptorHandlerFunctionalGroups();
        int[][] descriptor = h.createDescriptor(m);
        assertArrayEquals(counter.getOrganicFunctionalGroupCounts(), descriptor, text);
        assertArrayEquals(descriptor, h.decode(h.encode(descriptor)), text);
      }
    }
  }

  @Test
  void doubleBond() {
    for (String end : new String[] {"O", "NC"}) {
      for (String left : new String[] {"", "C"}) {
        int id = (end.equals("O") ? 0x290 : 0x220) + (left.isEmpty() ? 8 : 0);
        for (String right : new String[] {"CC", "C(C)C", "NC", "O"})
          check(left + "C(=" + end + ")N=" + right, id, PIN ? 1 : 0, PIN ? 0 : 1);
      }
    }
  }

  @Test
  void controls() {
    check("CC(=O)NC(=O)C", 0x290, 2, 0);
    check("O=CNC=O", 0x298, 2, 0);
    check("O=C1N(C)C1=O", 0x290, 2, 0);
    check("CC(=O)NC(=NC)C", 0x290, 1, 0);
    check("CC(=O)NC(=NC)C", 0x220, 1, 0);
    check("CC(=O)OC(=O)C", 0x291, 2, 0);
    check("CC(=O)SC(=O)C", 0x292, 2, 0);
    check("CC(=O)NCC=O", 0x290, 0, 1);
    check("CC(=O)NC=C", 0x290, 0, 1);
    check("CC(=O)NC", 0x290, 0, 1);
  }
}
