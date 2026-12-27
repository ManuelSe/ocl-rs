import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import org.junit.jupiter.api.Test;

class GraphStateTest {
  private static void fresh(StereoMolecule m, String smiles) {
    var rebuilt = Runner.parse(smiles);
    assertNotNull(rebuilt);
    var code = rebuilt.getIDCode();
    assertNotNull(code);
    assertEquals(code, m.getIDCode());
    assertEquals(rebuilt.getAllAtoms(), m.getAllAtoms());
    assertEquals(rebuilt.getAllBonds(), m.getAllBonds());
    assertEquals(rebuilt.getImplicitHydrogens(), m.getImplicitHydrogens());
  }

  @Test
  void emptyClearAndReuse() {
    var m = new StereoMolecule(1, 1);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(0, m.getAtoms());
    assertEquals(0, m.getFragmentNumbers(new int[0], false, true));
    assertEquals(-1, m.addAtom("InvalidElement"));
    assertEquals(0, m.addAtom("C"));
    assertEquals(-1, m.addBond(0, 0));
    assertEquals(0, m.getAllBonds());
    m.addAtom(8);
    m.addBond(0, 1);
    m.setAtomMass(0, 13);
    m.setAtomMapNo(0, 17, false);
    m.setAtomCustomLabel(0, "tag");
    m.setName("test");
    m.setFragment(true);
    m.getIDCode();
    m.clear();
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    assertNull(m.getName());
    assertFalse(m.isFragment());
    assertEquals(0, m.getAllBonds());
    assertEquals(0, m.addAtom(7));
    assertEquals(0, m.getAtomMapNo(0));
    assertNull(m.getAtomCustomLabel(0));
    assertEquals(0, m.getAtomMass(0));
    fresh(m, "N");
  }

  @Test
  void saltFragmentChargeAndMapping() {
    var m = Runner.parse("[Na+].CC(=O)[O-]");
    int[] parts = new int[5];
    assertEquals(2, m.getFragmentNumbers(parts, false, false));
    assertArrayEquals(new int[] {0, 1, 1, 1, 1}, parts);
    assertEquals(1, m.getAtomCharge(0));
    assertEquals(-1, m.getAtomCharge(4));
    m.getIDCode();
    assertArrayEquals(new int[] {-1, 0, 1, 2, 3}, m.stripSmallFragments());
    assertEquals(0, m.getAtomCharge(3));
    fresh(m, "CC(=O)O");
    assertNull(m.stripSmallFragments());
  }

  @Test
  void metalConnectivityModes() {
    var m = new StereoMolecule();
    m.addAtom(26);
    m.addAtom(7);
    m.addAtom(7);
    assertTrue(m.isMetalAtom(0));
    assertFalse(m.isMetalAtom(1));
    m.addBond(0, 1);
    m.addBond(2, 0);
    for (int i = 0; i < 2; i++) {
      assertEquals(cBondTypeMetalLigand, m.getBondType(i));
      assertEquals(0, m.getBondOrder(i));
    }
    int[] parts = new int[3];
    assertEquals(3, m.getFragmentNumbers(parts, false, false));
    assertArrayEquals(new int[] {0, 1, 2}, parts);
    assertEquals(1, m.getFragmentNumbers(parts, false, true));
    assertArrayEquals(new int[] {0, 0, 0}, parts);
    assertEquals(0, m.getConnAtoms(0));
    assertEquals(2, m.getAllConnAtomsPlusMetalBonds(0));
    assertNull(m.stripSmallFragments(true));
  }

  @Test
  void chargeMassAndRadicalEdits() {
    var m = Runner.parse("N");
    String neutral = m.getIDCode();
    m.setAtomCharge(0, 1);
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    fresh(m, "[NH4+]");
    assertEquals(4, m.getImplicitHydrogens());
    m.setAtomCharge(0, 0);
    assertEquals(neutral, m.getIDCode());
    assertEquals(3, m.getImplicitHydrogens());
    m.setAtomMass(0, 15);
    assertEquals(cHelperRings, m.getHelperArrayStatus());
    fresh(m, "[15NH3]");
    assertNotEquals(neutral, m.getIDCode());
    m.setAtomMass(0, 0);
    assertEquals(neutral, m.getIDCode());

    var carbon = Runner.parse("C");
    String methane = carbon.getIDCode();
    carbon.setAtomRadical(0, cAtomRadicalStateD);
    assertEquals(cHelperRings, carbon.getHelperArrayStatus());
    assertEquals(3, carbon.getImplicitHydrogens(0));
    fresh(carbon, "[CH3]");
    assertNotEquals(methane, carbon.getIDCode());
    carbon.setAtomRadical(0, cAtomRadicalStateNone);
    assertEquals(methane, carbon.getIDCode());
  }

  @Test
  void validationFailuresAndRepair() {
    var m = Runner.parse("FC(F)(F)F");
    assertDoesNotThrow(m::validate);
    int fifth = m.addAtom(9);
    m.setAtomX(fifth, m.getAtomX(1));
    m.setAtomY(fifth, m.getAtomY(1));
    m.addBond(1, fifth);
    assertEquals(
        "The distance between two atoms is too close.",
        assertThrows(Exception.class, m::validate).getMessage());
    m.setAtomZ(fifth, 1.0);
    assertEquals("atom valence exceeded", assertThrows(Exception.class, m::validate).getMessage());
    m.deleteAtom(fifth);
    assertDoesNotThrow(m::validate);
    fresh(m, "FC(F)(F)F");
    var ion = Runner.parse("[Cl-]");
    assertEquals(
        "unbalanced atom charge", assertThrows(Exception.class, ion::validate).getMessage());
    var sf = Runner.parse("FS(F)(F)(F)(F)F");
    sf.ensureHelperArrays(cHelperNeighbours);
    assertEquals(6, sf.getOccupiedValence(1));
    assertEquals(0, sf.getImplicitHydrogens(1));
    assertDoesNotThrow(sf::validate);
  }

  @Test
  void stableDeletionAndCompaction() {
    var m = Runner.parse("CCONCF");
    for (int a = 0; a < 6; a++) m.setAtomMapNo(a, 10 + a, false);
    m.getIDCode();
    m.deleteAtom(2);
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    fresh(m, "CC.NCF");
    assertEquals(13, m.getAtomMapNo(2));
    assertEquals(7, m.getAtomicNo(2));
    assertEquals(1, m.getBond(2, 3));
    assertEquals(2, m.getBond(3, 4));
    m.markAtomForDeletion(0);
    m.markAtomForDeletion(4);
    m.markBondForDeletion(1);
    assertArrayEquals(new int[] {-1, 0, 1, 2, -1}, m.deleteMarkedAtomsAndBonds());
    assertNull(m.deleteMarkedAtomsAndBonds());
    assertArrayEquals(
        new int[] {11, 13, 14},
        new int[] {m.getAtomMapNo(0), m.getAtomMapNo(1), m.getAtomMapNo(2)});
    fresh(m, "C.N.C");
  }

  @Test
  void deletionReducesOppositeCharge() {
    var m = Runner.parse("C[N+](=O)[O-]");
    assertEquals(1, m.getAtomCharge(1));
    m.markAtomForDeletion(3);
    assertArrayEquals(new int[] {0, 1, 2, -1}, m.deleteMarkedAtomsAndBonds());
    assertEquals(0, m.getAtomCharge(1));
    fresh(m, "CN=O");
  }

  @Test
  void copyIsolationAndAppendMapping() {
    var m = Runner.parse("[13CH3]CO");
    m.setAtomMapNo(0, 21, false);
    m.setAtomCustomLabel(0, "tag");
    double x = m.getAtomX(0);
    String code = m.getIDCode();
    var dest = Runner.parse("N#N");
    m.copyMolecule(dest);
    for (var copy : new StereoMolecule[] {dest, m.getCompactCopy(), new StereoMolecule(m)}) {
      assertEquals(code, copy.getIDCode());
      assertEquals("tag", copy.getAtomCustomLabel(0));
      assertEquals(21, copy.getAtomMapNo(0));
      copy.setAtomX(0, x + 10);
      copy.setAtomMass(0, 0);
      copy.setAtomCustomLabel(0, "copy");
      copy.setAtomMapNo(0, 88, false);
      copy.deleteBond(1);
      fresh(copy, "CC.O");
      assertEquals("tag", m.getAtomCustomLabel(0));
      assertEquals(21, m.getAtomMapNo(0));
      assertEquals(13, m.getAtomMass(0));
      assertEquals(x, m.getAtomX(0));
      assertEquals(2, m.getAllBonds());
      assertEquals(code, m.getIDCode());
    }
    var joined = Runner.parse("N#N");
    assertArrayEquals(new int[] {2, 3, 4}, joined.addMolecule(m));
    fresh(joined, "N#N.[13CH3]CO");
    assertEquals(13, joined.getAtomMass(2));
    assertEquals(21, joined.getAtomMapNo(2));
  }

  @Test
  void bondOrderAndRestoration() {
    var m = Runner.parse("CC");
    String ethane = m.getIDCode();
    m.setBondOrder(0, 2);
    assertEquals(cHelperNone, m.getHelperArrayStatus());
    fresh(m, "C=C");
    assertEquals(4, m.getImplicitHydrogens());
    assertEquals(2, m.getConnBondOrder(0, 0));
    assertNotEquals(ethane, m.getIDCode());
    m.setBondType(0, cBondTypeTriple);
    fresh(m, "C#C");
    assertEquals(2, m.getImplicitHydrogens());
    m.setBondOrder(0, 1);
    assertEquals(ethane, m.getIDCode());
    assertEquals(6, m.getImplicitHydrogens());
  }

  // Pinned discrepancy. An upstream fix should fail this characterization for review.
  @Test
  void duplicateBondUpgradeLeavesCachedSingle() {
    var m = Runner.parse("CC");
    String ethane = m.getIDCode();
    assertEquals(0, m.addBond(1, 0, cBondTypeDouble));
    assertEquals(1, m.getAllBonds());
    assertEquals(2, m.getBondOrder(0));
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(1, m.getConnBondOrder(0, 0));
    assertEquals(6, m.getImplicitHydrogens());
    assertEquals(ethane, m.getIDCode());
    m.invalidateHelperArrays(cHelperCIP);
    fresh(m, "C=C");
    assertEquals(4, m.getImplicitHydrogens());
    assertEquals(2, m.getConnBondOrder(0, 0));
    assertNotEquals(ethane, m.getIDCode());
  }

  @Test
  void explicitSulfurValence() {
    var m = Runner.parse("S");
    m.setAtomAbnormalValence(0, 4);
    m.invalidateHelperArrays(cHelperCIP);
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(4, m.getImplicitHydrogens());
    assertEquals(4, m.getAtomAbnormalValence(0));
    m.setAtomAbnormalValence(0, 15);
    assertEquals(4, m.getAtomAbnormalValence(0));
    m.setAtomAbnormalValence(0, -1);
    m.invalidateHelperArrays(cHelperCIP);
    fresh(m, "S");
    assertEquals(2, m.getImplicitHydrogens());
  }

  // Pinned discrepancy. Compare independent edit histories reaching the same valence.
  @Test
  void abnormalValenceLeavesCachedIdentity() {
    var m = Runner.parse("S");
    String original = m.getIDCode();
    m.setAtomAbnormalValence(0, 4);
    assertEquals(4, m.getImplicitHydrogens());
    assertEquals(original, m.getIDCode());
    var rebuilt = new StereoMolecule();
    rebuilt.addAtom(16);
    rebuilt.setAtomAbnormalValence(0, 4);
    assertNotEquals(original, rebuilt.getIDCode());
    m.invalidateHelperArrays(cHelperCIP);
    assertEquals(rebuilt.getIDCode(), m.getIDCode());
    valenceCache(true);
  }

  @Test
  void exhaustiveChainCuts() {
    // Binary reflected Gray code visits every subset of the eight possible edges once.
    var m = new StereoMolecule(1, 1);
    for (int i = 0; i < 9; i++) m.addAtom(6);
    int previous = 0;
    for (int step = 0; step < 256; step++) {
      int mask = step ^ (step >>> 1);
      String context = "step " + step;
      if (step > 0) {
        int edge = Integer.numberOfTrailingZeros(mask ^ previous);
        if ((mask & (1 << edge)) != 0) m.addBond(edge, edge + 1);
        else m.deleteBond(m.getBond(edge, edge + 1));
        assertEquals(cHelperNone, m.getHelperArrayStatus(), context);
      }
      previous = mask;
      m.ensureHelperArrays(cHelperRings);
      int edges = Integer.bitCount(mask);
      assertEquals(edges, m.getAllBonds(), context);
      assertEquals(36 - 2 * edges, m.getImplicitHydrogens(), context);
      int[] labels = new int[9];
      assertEquals(9 - edges, m.getFragmentNumbers(labels, false, false), context);
      StringBuilder smiles = new StringBuilder("C");
      int fragment = 0;
      for (int i = 0; i < 9; i++) {
        int degree = Integer.bitCount(mask & (3 << i) >> 1);
        assertEquals(degree, m.getConnAtoms(i), context);
        assertEquals(4 - degree, m.getImplicitHydrogens(i), context);
        if (i != 0) {
          boolean joined = (mask & (1 << (i - 1))) != 0;
          assertEquals(joined, m.getBond(i - 1, i) >= 0, context);
          if (!joined) {
            fragment++;
            smiles.append('.');
          }
          smiles.append('C');
        }
        assertEquals(fragment, labels[i], context);
      }
      fresh(m, smiles.toString());
    }
  }

  private static void valenceCache(boolean pinned) {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
      var m = new StereoMolecule();
      m.addAtom(6);
      m.addAtom(1);
      m.addBond(0, 1, cBondTypeSingle);
      m.ensureHelperArrays(level);
      assertEquals(1, m.getAtoms());
      m.setAtomAbnormalValence(1, 1);
      assertFalse(m.isSimpleHydrogen(1));
      m.ensureHelperArrays(level);
      assertEquals(pinned ? 1 : 2, m.getAtoms());
      assertEquals(pinned ? 0 : 1, m.getBonds());
      m.setAtomAbnormalValence(1, -1);
      m.ensureHelperArrays(level);
      assertTrue(m.isSimpleHydrogen(1));
      assertEquals(1, m.getAtoms());
    }
    for (int[] edit : new int[][] {{6, 2}, {7, 3}, {15, 5}, {16, 6}}) {
      var m = new StereoMolecule();
      m.addAtom(edit[0]);
      String before = m.getIDCode();
      m.setAtomAbnormalValence(0, edit[1]);
      m.ensureHelperArrays(cHelperCIP);
      String after = new StereoMolecule(m).getIDCode();
      assertNotEquals(before, after);
      assertEquals(pinned ? before : after, m.getIDCode());
    }
  }

  @Test
  void directValenceConstruction() {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomAbnormalValence(0, 2);
    assertEquals(cAtomRadicalStateS, m.getAtomRadical(0));
    String code = m.getIDCode();
    var decoded = new com.actelion.research.chem.IDCodeParser().getCompactMolecule(code);
    assertEquals(cAtomRadicalStateS, decoded.getAtomRadical(0));
    assertEquals(2, decoded.getAtomAbnormalValence(0));
    for (int invalid : new int[] {-2, 15}) {
      m.setAtomAbnormalValence(0, invalid);
      assertEquals(code, m.getIDCode());
      assertEquals(2, m.getAtomAbnormalValence(0));
    }
    m.setAtomAbnormalValence(0, -1);
    assertEquals(cAtomRadicalStateNone, m.getAtomRadical(0));
    assertEquals(4, m.getImplicitHydrogens(0));
  }
}
