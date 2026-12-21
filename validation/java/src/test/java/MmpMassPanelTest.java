import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mmp.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class MmpMassPanelTest {
  // mmp-002. The pin also includes D and T in both fragment size and cut eligibility.
  private static final boolean PIN = true;

  private static MMPFragmenter fragments(String s) {
    return new MMPFragmenter(new SmilesParser().parseMolecule(s));
  }

  @Test
  void isotopeThreshold() {
    for (String isotope : List.of("[2H]", "[3H]")) {
      var f = fragments(isotope + "CCCC");
      var rows = f.getMoleculeIndexesID(false);
      // Cutting off the isotope leaves a four-carbon key. Cutting off the terminal
      // methyl leaves a three-carbon key plus D or T and misses the threshold.
      assertEquals(PIN ? 2 : 1, rows.size());
      assertEquals(4, rows.get(0).getKeysIDAtoms()[0]);
      var row = rows.stream().filter(r -> r.getBondIndexes()[0] == 0).findFirst().orElseThrow();
      assertEquals(PIN ? 1 : 0, row.getValueIDAtoms());
      var table = new MMPUniqueFragments();
      table.addFragment(row.getValueID());
      assertEquals(PIN ? 1 : 0, table.getFragmentAtoms(row.getValueID()));
      var value = new IDCodeParser(false).getCompactMolecule(row.getValueID());
      int h = value.getAtomicNo(0) == 1 ? 0 : 1;
      assertEquals(1, value.getAtomicNo(h));
      assertEquals(isotope.equals("[2H]") ? 2 : 3, value.getAtomMass(h));
      f.generateWholeMoleculeVariations();
      for (var variant : rows)
        if (variant.getBondIndexes()[0] == -1) {
          assertEquals(PIN ? 5 : 4, variant.getKeysIDAtoms()[0]);
          String[] keys = variant.getKeysID();
          var lookup =
              new MMPFragmenter.MoleculeIndexID(
                  keys, variant.getValueID(), null, 0, new int[] {-1}, new int[] {-1});
          assertArrayEquals(variant.getKeysIDAtoms(), lookup.getKeysIDAtoms());
          table.addFragment(keys[0]);
          assertEquals(PIN ? 5 : 4, table.getFragmentAtoms(keys[0]));
        }
      assertTrue(rows.stream().anyMatch(r -> r.getBondIndexes()[0] == -1));
    }
  }

  @Test
  void nonHydrogenControls() {
    for (String s : List.of("[13CH3]CCCC", "[Li]CCCC", "[Fe]CCCC")) {
      var rows = fragments(s).getMoleculeIndexesID(false);
      assertEquals(2, rows.size());
      for (var r : rows) {
        assertArrayEquals(new int[] {4}, r.getKeysIDAtoms());
        assertEquals(1, r.getValueIDAtoms());
      }
    }
  }
}
