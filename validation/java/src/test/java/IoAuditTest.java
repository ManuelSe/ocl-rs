import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class IoAuditTest {
  private static final long TWO = cAtomQFNot0Hydrogen | cAtomQFNot1Hydrogen;
  private static final long THREE = TWO | cAtomQFNot2Hydrogen;
  private static final int[] ELEMENTS = {
    5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 26, 35, 53
  };

  private static StereoMolecule read(String text) {
    var m = new StereoMolecule();
    assertTrue(new MolfileParser().parse(m, text));
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static boolean matches(StereoMolecule query, String target) {
    var search = new SSSearcher();
    search.setMol(query, new SmilesParser().parseMolecule(target));
    return search.isFragmentInMolecule();
  }

  private static String write(int version, long flags) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomQueryFeature(0, flags, true);
    m.setAtomMapNo(0, 17, false);
    m.ensureHelperArrays(cHelperCIP);
    assertTrue(m.isFragment());
    assertEquals(flags, m.getAtomQueryFeatures(0) & cAtomQFHydrogen);
    assertEquals(17, m.getAtomMapNo(0));
    return version == 2
        ? new MolfileCreator(m, false).getMolfile()
        : new MolfileV3Creator(m, false).getMolfile();
  }

  @Test
  void hydrogenControl() {
    for (int version : new int[] {2, 3}) {
      String encoded = write(version, TWO);
      var m = read(encoded);
      assertEquals(TWO, m.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      assertEquals(17, m.getAtomMapNo(0));
      assertTrue(matches(m, "C=C"));
      String manual =
          version == 2
              ? encoded.replace(" C   0  0  0  3", " C   0  0  0  4")
              : encoded.replace("HCOUNT=2", "HCOUNT=3");
      var q = read(manual);
      assertEquals(THREE, q.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      assertEquals(17, q.getAtomMapNo(0));
      assertFalse(matches(q, "C=C"));
      assertTrue(matches(q, "CC"));
    }
  }

  @Test
  void threeHydrogenLoss() {
    for (int version : new int[] {2, 3}) {
      String encoded = write(version, THREE);
      var m = read(encoded);
      // io-001. Both writers omit the query. V2000 also shifts later fields left.
      assertEquals(0, m.getAtomQueryFeatures(0) & cAtomQFHydrogen);
      assertEquals(version == 2 ? 0 : 17, m.getAtomMapNo(0));
      if (version == 2) {
        String row = encoded.lines().skip(4).findFirst().orElseThrow();
        assertEquals(
            write(2, TWO).lines().skip(4).findFirst().orElseThrow().length() - 3, row.length());
        assertEquals("17", row.substring(57, 60).trim());
      } else assertFalse(encoded.contains("HCOUNT="));
    }
  }

  private static String list(int n) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomList(0, Arrays.copyOf(ELEMENTS, n), false);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(n, m.getAtomList(0).length);
    assertEquals(n == 17, matches(m, "I"));
    return new MolfileV3Creator(m, false).getMolfile();
  }

  @Test
  void listControl() {
    var m = read(list(16));
    assertArrayEquals(Arrays.copyOf(ELEMENTS, 16), m.getAtomList(0));
    assertTrue(matches(m, "Br"));
    assertFalse(matches(m, "I"));
    var swapped = read(list(16).replace(",Br]", ",I]"));
    assertTrue(matches(swapped, "I"));
    assertFalse(matches(swapped, "Br"));
  }

  @Test
  void atomListTruncation() {
    String encoded = list(17);
    assertTrue(encoded.contains("[B,C,N,O,F,Na,Mg,Al,Si,P,S,Cl,K,Ca,Fe,Br,I]"));
    var m = read(encoded);
    // io-002. The seventeenth allowed element disappears on input.
    assertArrayEquals(Arrays.copyOf(ELEMENTS, 16), m.getAtomList(0));
    assertTrue(matches(m, "Br"));
    assertFalse(matches(m, "I"));
  }

  private static StereoMolecule labeled(int carbon, int oxygen) {
    String input =
        """
        methanol
          test

          0  0  0  0  0  0              0 V3000
        M  V30 BEGIN CTAB
        M  V30 COUNTS 2 1 1 0 0
        M  V30 BEGIN ATOM
        M  V30 %1$d C 0 0 0 17
        M  V30 %2$d O 1 0 0 42
        M  V30 END ATOM
        M  V30 BEGIN BOND
        M  V30 1 1 %1$d %2$d
        M  V30 END BOND
        M  V30 BEGIN SGROUP
        M  V30 1 DAT 1 ATOMS=(1 %1$d) FIELDNAME="NOSEARCH_OCL_CUSTOM_LABEL" -
        M  V30 FIELDDATA="tag"
        M  V30 END SGROUP
        M  V30 END CTAB
        M  END
        """
            .formatted(carbon, oxygen);
    var m = read(input);
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(6, m.getAtomicNo(0));
    assertEquals(8, m.getAtomicNo(1));
    assertEquals(0, m.getBondAtom(0, 0));
    assertEquals(1, m.getBondAtom(1, 0));
    assertEquals(17, m.getAtomMapNo(0));
    assertEquals(42, m.getAtomMapNo(1));
    return m;
  }

  @Test
  void labelControl() {
    var m = labeled(1, 2);
    assertEquals("tag", m.getAtomCustomLabel(0));
    assertNull(m.getAtomCustomLabel(1));
  }

  @Test
  void labelRemapping() {
    var m = labeled(2, 1);
    // io-003. ATOMS references carbon by file ID 2, but O gets the label.
    assertNull(m.getAtomCustomLabel(0));
    assertEquals("tag", m.getAtomCustomLabel(1));
  }
}
