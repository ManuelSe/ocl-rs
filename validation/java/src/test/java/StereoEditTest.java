import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StereoEditTest {
  private static final boolean PIN = true;
  private static final int SIMPLE = cHelperSymmetrySimple,
      HETERO = cHelperSymmetryStereoHeterotopicity;
  private static final String AXIS = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";
  private static final String PAIR = "C[C@H](F)[C@@H](Cl)Br";
  private static final String CENTER = "C[C@H](F)Cl";

  private static StereoMolecule read(String smiles) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(42);
    return Objects.requireNonNull(p.parseMolecule(smiles));
  }

  @Test
  void switchingModes() {
    for (String s : List.of("FC(F)=CCl", "CC(C)=CBr", "FC(F)=C(F)C"))
      for (int initial : new int[] {SIMPLE, HETERO}) {
        var m = read(s);
        int second = initial == SIMPLE ? HETERO : SIMPLE;
        for (int i = 0; i < 6; i++) {
          int request = i % 2 == 0 ? initial : second;
          m.ensureHelperArrays(request);
          int active = PIN && i > 0 ? second : request;
          assertEquals(active == SIMPLE, m.getSymmetryRank(0) == m.getSymmetryRank(2));
          assertEquals(PIN && i > 0 ? SIMPLE | HETERO : request, m.getHelperArrayStatus());
          var c = m.getCanonizer();
          m.ensureHelperArrays(request);
          assertSame(c, m.getCanonizer());
        }
      }
    var m = read("CN(CC)CCC");
    int extra = cHelperBitIncludeNitrogenParities;
    m.ensureHelperArrays(cHelperCIP | extra);
    assertEquals(1, m.getStereoCenterCount());
    m.ensureHelperArrays(SIMPLE);
    assertEquals(0, m.getStereoCenterCount());
    m.ensureHelperArrays(cHelperCIP | extra);
    assertEquals(PIN ? 0 : 1, m.getStereoCenterCount());
  }

  @Test
  void freshRanks() {
    for (int mode : new int[] {SIMPLE, HETERO}) {
      for (String s : List.of("FC(F)=CCl", "CC(C)=CBr", "FC(F)=C(F)C")) {
        var m = read(s);
        m.ensureHelperArrays(mode);
        assertEquals(mode == SIMPLE, m.getSymmetryRank(0) == m.getSymmetryRank(2));
      }
      var m = read("CCC");
      m.ensureHelperArrays(mode);
      assertEquals(m.getSymmetryRank(0), m.getSymmetryRank(2));
    }
  }

  @Test
  void nitrogenPolicy() {
    var m = new StereoMolecule(8, 7);
    for (boolean enabled : new boolean[] {false, true, true, false}) {
      m.setAssignParitiesToNitrogen(enabled);
      m.clear();
      read("CN(CC)CCC").copyMolecule(m);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(enabled ? 1 : 0, m.getStereoCenterCount());
      assertEquals(enabled ? cAtomParityUnknown : cAtomParityNone, m.getAtomParity(1));
      assertEquals(enabled, (m.getHelperArrayStatus() & cHelperBitIncludeNitrogenParities) != 0);
    }
    var salt = read("[N+](C)(CC)(CCC)CCCC");
    for (boolean enabled : new boolean[] {true, false}) {
      salt.setAssignParitiesToNitrogen(enabled);
      assertEquals(1, salt.getStereoCenterCount());
    }
  }

  private static StereoMolecule axis(int parity, int group) {
    var m = read(AXIS);
    m.ensureHelperArrays(cHelperRings);
    assertTrue(m.isBINAPChiralityBond(4));
    m.setBondParity(4, parity, false);
    m.setStereoBondFromBondParity(4);
    m.setBondESR(4, cESRTypeAnd, group);
    return m;
  }

  @Test
  void stripAxis() {
    for (int p : new int[] {cBondParityEor1, cBondParityZor2})
      for (int level : new int[] {cHelperParities, cHelperCIP, SIMPLE, HETERO}) {
        var m = axis(p, 0);
        m.ensureHelperArrays(level);
        assertEquals(p, m.getBondParity(4));
        assertEquals(cESRTypeAnd, m.getBondESRType(4));
        assertArrayEquals(new int[] {1}, m.getESRGroupMemberCounts()[cESRTypeAnd]);
        m.stripStereoInformation();
        assertEquals(0, m.getHelperArrayStatus() & cHelperBitsStereo);
        assertEquals(PIN ? cESRTypeAnd : cESRTypeAbs, m.getBondESRType(4));
        assertEquals(PIN ? 0 : -1, m.getBondESRGroup(4));
        for (int b = 0; b < m.getAllBonds(); b++) assertFalse(m.isStereoBond(b));
        m.ensureHelperArrays(level);
        assertEquals(cESRTypeAbs, m.getBondESRType(4));
        assertEquals(cBondParityUnknown, m.getBondParity(4));
        assertEquals(read(AXIS).getIDCode(), m.getIDCode());
      }
  }

  @Test
  void stripCenters() {
    for (int t : new int[] {cESRTypeAbs, cESRTypeAnd, cESRTypeOr}) {
      var m = read(CENTER + ".F/C=C/Cl");
      m.setAtomESR(1, t, 0);
      m.stripStereoInformation();
      assertEquals(cESRTypeAbs, m.getAtomESRType(1));
      assertTrue(m.isAtomConfigurationUnknown(1));
      assertEquals(cBondTypeCross, m.getBondType(4));
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(cAtomParityUnknown, m.getAtomParity(1));
      assertEquals(cBondParityUnknown, m.getBondParity(4));
      assertEquals(1, m.getStereoCenterCount());
      assertEquals("unknown chirality", m.getChiralText());
      m.setUnknownParitiesToExplicitlyUnknown();
      assertTrue(m.isAtomConfigurationUnknown(1));
      assertEquals(cBondTypeCross, m.getBondType(4));
    }
  }

  @Test
  void withoutCoordinates() {
    for (String s :
        List.of(
            CENTER,
            "C[C@@H](F)Cl",
            "F/C=C/Cl",
            "F/C=C\\Cl",
            "CC(F)Cl",
            "F[C@](Cl)(Br)I",
            "CCO",
            "CC=CCl",
            "F/C=C/C=C/F",
            PAIR)) {
      String id = read(s).getIDCode();
      var parsed = new IDCodeParser(false).getCompactMolecule(id);
      var drawn = new IDCodeParser(true).getCompactMolecule(id);
      drawn.ensureHelperArrays(cHelperParities);
      for (var m : List.of(parsed, parsed.getCompactCopy(), new StereoMolecule(parsed))) {
        m.ensureHelperArrays(cHelperParities);
        int state = m.getHelperArrayStatus();
        assertEquals(cHelperParities, state);
        assertNull(m.getIDCode());
        assertNull(m.getIDCoordinates());
        assertNull(m.getCanonizer());
        for (int a = 0; a < m.getAtoms(); a++) {
          int i = a;
          if (PIN) assertThrows(NullPointerException.class, () -> m.getAbsoluteAtomParity(i));
          else assertEquals(drawn.getAbsoluteAtomParity(i), m.getAbsoluteAtomParity(i));
        }
        for (int b = 0; b < m.getBonds(); b++) {
          int i = b;
          if (PIN) assertThrows(NullPointerException.class, () -> m.getAbsoluteBondParity(i));
          else assertEquals(drawn.getAbsoluteBondParity(i), m.getAbsoluteBondParity(i));
        }
        assertEquals(state, m.getHelperArrayStatus());
        assertNull(m.getCanonizer());
        for (int a = 0; a < m.getAllAtoms(); a++) {
          assertEquals(0, m.getAtomX(a));
          assertEquals(0, m.getAtomY(a));
          assertEquals(0, m.getAtomZ(a));
        }
      }
    }
  }

  @Test
  void parityOrder() {
    var m = read("F[C@](Cl)(Br)I");
    m.ensureHelperArrays(cHelperParities);
    int atom = m.getAbsoluteAtomParity(1);
    assertTrue(atom == cAtomParity1 || atom == cAtomParity2);
    int original = m.getAtomParity(1);
    int[] ligands = {0, 2, 3, 4};
    int count = 0;
    for (int a : ligands)
      for (int b : ligands)
        for (int c : ligands)
          for (int d : ligands) {
            int[] map = {a, 1, b, c, d};
            if (Arrays.stream(map).distinct().count() != 5) continue;
            int cycles = 0;
            boolean[] seen = new boolean[5];
            for (int i : ligands)
              if (!seen[i]) {
                cycles++;
                for (int j = i; !seen[j]; j = map[j]) seen[j] = true;
              }
            assertEquals(cycles % 2 == 0 ? original : 3 - original, m.translateTHParity(1, map));
            count++;
          }
    assertEquals(24, count);
    m.swapAtoms(0, 3);
    m.ensureHelperArrays(cHelperParities);
    assertEquals(atom, m.getAbsoluteAtomParity(1));
    assertEquals(3 - original, m.getAtomParity(1));
    var alkene = read("F/C=C/Cl");
    alkene.ensureHelperArrays(cHelperParities);
    int bond = alkene.getAbsoluteBondParity(1);
    assertEquals(cBondParityEor1, bond);
    alkene.swapAtoms(0, 3);
    alkene.ensureHelperArrays(cHelperParities);
    assertEquals(bond, alkene.getAbsoluteBondParity(1));
  }

  @Test
  void sparseGroups() {
    for (int level : new int[] {cHelperParities, cHelperCIP, SIMPLE, HETERO}) {
      var pair = read(PAIR);
      pair.setAtomESR(1, cESRTypeAnd, 0);
      pair.setAtomESR(3, cESRTypeAnd, 1);
      pair.ensureHelperArrays(level);
      assertArrayEquals(new int[] {1, 1}, pair.getESRGroupMemberCounts()[cESRTypeAnd]);
      pair.setAtomESR(1, cESRTypeAbs, 0);
      pair.ensureHelperArrays(level);
      assertEquals(0, pair.getAtomESRGroup(3));
      assertEquals(PIN ? "2 stereo isomers" : "two epimers", pair.getChiralText());
      String id = pair.getIDCode();
      pair.invalidateHelperArrays(cHelperBitsStereo);
      pair.ensureHelperArrays(level);
      assertEquals("two epimers", pair.getChiralText());
      assertEquals(id, pair.getIDCode());
      for (int group : new int[] {1, 7, 31}) {
        for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
          var m = read(CENTER);
          m.setAtomESR(1, type, group);
          m.ensureHelperArrays(level);
          boolean and = type == cESRTypeAnd;
          String expected = and ? "both enantiomers" : "this or other enantiomer";
          assertEquals(
              PIN ? (and ? "2 stereo isomers" : "one stereo isomer") : expected, m.getChiralText());
          m.invalidateHelperArrays(cHelperBitsStereo);
          assertEquals(expected, m.getChiralText());
        }
        var axial = axis(cBondParityEor1, group);
        axial.ensureHelperArrays(level);
        assertEquals(PIN ? "2 stereo isomers" : "both enantiomers", axial.getChiralText());
      }
    }
  }

  @Test
  void separateGroups() throws Exception {
    var m = read(PAIR);
    m.validate();
    assertEquals("this enantiomer", m.getChiralText());
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr}) {
      m.setAtomESR(1, t, 0);
      m.setAtomESR(3, t, 1);
      var counts = m.getESRGroupMemberCounts();
      assertNull(counts[cESRTypeAbs]);
      assertArrayEquals(new int[] {1, 1}, counts[t]);
      counts[t][0] = 19;
      assertArrayEquals(new int[] {1, 1}, m.getESRGroupMemberCounts()[t]);
      assertEquals(t == cESRTypeAnd ? "4 stereo isomers" : "one stereo isomer", m.getChiralText());
      m.setAtomESR(3, t, 0);
      assertArrayEquals(new int[] {2}, m.getESRGroupMemberCounts()[t]);
      assertEquals(
          t == cESRTypeAnd ? "both enantiomers" : "this or other enantiomer", m.getChiralText());
    }
    var unknown = read("CC(F)Cl");
    unknown.setAtomESR(1, cESRTypeAnd, 0);
    assertEquals(
        StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED,
        assertThrows(Exception.class, unknown::validate).getMessage());
  }

  @Test
  void fragmentOwnership() {
    var source = read(CENTER + ".[Na+].[13CH3]O");
    source.setName("mixture");
    source.ensureHelperArrays(cHelperCIP);
    int[] index = new int[source.getAllAtoms()];
    assertEquals(3, source.getFragmentNumbers(index, false, false));
    var parts = source.getFragments();
    var explicit = source.getFragments(index, 3);
    String[] smiles = {CENTER, "[Na+]", "[13CH3]O"};
    for (int i = 0; i < 3; i++) {
      assertEquals("mixture", parts[i].getName());
      assertEquals(read(smiles[i]).getIDCode(), parts[i].getIDCode());
      assertEquals(parts[i].getIDCode(), explicit[i].getIDCode());
      assertNotSame(parts[i].getAtomCoordinates(0), explicit[i].getAtomCoordinates(0));
    }
    parts[0].clear();
    assertEquals(7, source.getAllAtoms());
    var dst = source.createMolecule(2, 1);
    source.copyMoleculeProperties(dst);
    assertEquals("mixture", dst.getName());
    assertEquals(0, dst.getAllAtoms());
    assertEquals(0, dst.getHelperArrayStatus());
  }
}
