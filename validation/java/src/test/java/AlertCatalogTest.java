import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.ugly.*;
import java.util.*;
import org.junit.jupiter.api.Test;

/** Pattern labels and reporting only. No biological or safety interpretation. */
class AlertCatalogTest {
  private static StereoMolecule ring(int mask, int element, int shift, boolean aromatic) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 6; i++) m.addAtom(6);
    for (int i = 0; i < 6; i++) {
      m.addBond(
          i,
          (i + 1) % 6,
          aromatic && i % 2 == shift ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
      if ((mask & (1 << i)) != 0) m.addBond(i, m.addAtom(element), Molecule.cBondTypeSingle);
    }
    return m;
  }

  private static long[] index(StereoMolecule m) {
    return new SSSearcherWithIndex().createLongIndex(new StereoMolecule(m));
  }

  @Test
  void haloThreshold() {
    var detector = new NastyFunctionDetector();
    for (int element : new int[] {9, 17, 35, 53})
      for (int mask = 0; mask < 64; mask++)
        for (int variant = 0; variant < 3; variant++) {
          var m = ring(mask, element, variant % 2, variant < 2);
          var expected = variant < 2 && Integer.bitCount(mask) > 2;
          var fp = index(m);
          var copy = fp.clone();
          String tag = element + "/" + mask + "/" + variant;
          var names = detector.getNastyFunctionList(m, fp);
          assertEquals(expected, Arrays.asList(names).contains("polyhalo aromatic ring"), tag);
          assertEquals(String.join("; ", names), detector.getNastyFunctionString(m, null), tag);
          assertArrayEquals(copy, fp);
        }
  }

  @Test
  void adjacentHydroxyls() {
    var detector = new PainsDetector();
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < i; j++)
        for (int variant = 0; variant < 3; variant++) {
          var m = ring((1 << i) | (1 << j), 8, variant % 2, variant < 2);
          boolean adjacent = i - j == 1 || i - j == 5;
          var expected = variant < 2 && adjacent;
          var fp = index(m);
          var names = detector.getPainsList(m, fp);
          assertEquals(
              expected,
              Arrays.asList(names).contains("catechol_A(92)"),
              i + "/" + j + "/" + variant);
          assertEquals(String.join("; ", names), detector.getPainsString(m, null));
        }
  }

  @Test
  void reporting() throws Exception {
    var detector = new NastyFunctionDetector();
    var pains = new PainsDetector();
    var parser = new SmilesParser();
    var empty = parser.parseMolecule("CC");
    var both = parser.parseMolecule("C1CO1.COO");
    var repeated = parser.parseMolecule("COO.COO");
    assertArrayEquals(new String[0], detector.getNastyFunctionList(empty, null));
    assertEquals("", pains.getPainsString(empty, null));
    assertArrayEquals(
        new String[] {"oxiran/aziridine", "peroxo"}, detector.getNastyFunctionList(both, null));
    assertEquals("oxiran/aziridine; peroxo", detector.getNastyFunctionString(both, index(both)));
    assertEquals("peroxo", detector.getNastyFunctionString(repeated, null));
    assertEquals("", detector.getNastyFunctionString(empty, null));
  }

  @Test
  void repeatedRings() throws Exception {
    var detector = new NastyFunctionDetector();
    var parser = new SmilesParser();
    var m = parser.parseMolecule("Fc1c(Cl)c(Br)ccc1.Ic1c(F)c(F)ccc1");
    assertArrayEquals(
        new String[] {"polyhalo aromatic ring", "polyhalo aromatic ring"},
        detector.getNastyFunctionList(m, index(m)));
    var n = parser.parseMolecule("Fc1c(Cl)cccc1.Ic1c(F)cccc1");
    assertEquals("", detector.getNastyFunctionString(n, null));
  }

  @Test
  void chargeEdits() throws Exception {
    var detector = new NastyFunctionDetector();
    var m = new SmilesParser().parseMolecule("CCC");
    for (int level :
        new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
      m.ensureHelperArrays(level);
      for (int charge : new int[] {1, 0, -1, 0}) {
        m.setAtomCharge(1, charge);
        boolean expected = charge == 1;
        var names = Arrays.asList(detector.getNastyFunctionList(m, index(m)));
        assertEquals(expected, names.contains("carbenium"));
        assertEquals(
            expected, Arrays.asList(detector.getNastyFunctionList(m, null)).contains("carbenium"));
        assertEquals(charge, m.getAtomCharge(1));
      }
    }
  }
}
