import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphConstructionTest {
  private static final boolean PIN = true;

  private static ExtendedMolecule graph(String s) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(126);
    ExtendedMolecule m = new ExtendedMolecule(parser.parseMolecule(s));
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static void cycle(Molecule m, int n, double length, int piBonds) {
    assertEquals(n, m.getAllAtoms());
    assertEquals(n, m.getAllBonds());
    int[] degree = new int[n];
    int doubles = 0;
    for (int b = 0; b < n; b++) {
      int a = m.getBondAtom(0, b), z = m.getBondAtom(1, b);
      assertNotEquals(a, z);
      degree[a]++;
      degree[z]++;
      double d = Math.hypot(m.getAtomX(a) - m.getAtomX(z), m.getAtomY(a) - m.getAtomY(z));
      assertEquals(length, d, length * 1e-11);
      if (m.getBondOrder(b) == 2) doubles++;
      else assertEquals(1, m.getBondOrder(b));
    }
    assertEquals(piBonds, doubles);
    ExtendedMolecule x = new ExtendedMolecule(m);
    x.ensureHelperArrays(cHelperRings);
    for (int a = 0; a < n; a++) {
      assertEquals(2, degree[a]);
      assertEquals(n, x.getAtomRingSize(a));
      assertEquals(1, x.getAtomRingCount(a, n));
    }
    assertEquals(2 * n - 2 * piBonds, x.getImplicitHydrogens());
  }

  private static Molecule edge(double length, int type, double theta, boolean reverse) {
    Molecule m = new Molecule(2, 1);
    m.addAtom(2., -3.);
    m.addAtom(2 + length * Math.cos(theta), -3 + length * Math.sin(theta));
    m.addBond(reverse ? 1 : 0, reverse ? 0 : 1, type);
    return m;
  }

  @Test
  void scaledRings() {
    for (double length : new double[] {1., 1.5, 2., 3.}) {
      for (int k = 0; k < 3; k++) {
        Molecule m = k == 2 ? edge(length, cBondTypeSingle, 0, false) : new Molecule();
        if (k == 1) m.addAtom(0., 0.);
        assertTrue(
            k == 0
                ? m.addRing(0, 0, 6, false, length)
                : k == 1
                    ? m.addRingToAtom(0, 6, false, length)
                    : m.addRingToBond(0, 6, false, 24.));
        if (PIN) assertEquals(k == 2 ? 2 : 1, m.getAllAtoms());
        else cycle(m, 6, length, 0);
      }
      Molecule ar = new Molecule();
      if (PIN)
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> ar.addRing(0, 0, 6, true, length));
      else {
        assertTrue(ar.addRing(0, 0, 6, true, length));
        cycle(ar, 6, length, 3);
      }
    }
  }

  @Test
  void editorScale() {
    for (double length : new double[] {8, 12, 24, 36, 48})
      for (int n = 3; n <= 8; n++) {
        Molecule m = new Molecule(1, 1);
        assertTrue(m.addRing(3, -7, n, false, length));
        cycle(m, n, length, 0);
        for (int r = 0; r < 8; r++) {
          double theta = (r + .25) * Math.PI / 4;
          Molecule f = edge(length, cBondTypeSingle, theta, (r & 1) != 0);
          assertTrue(f.addRingToBond(0, n, false, 24));
          cycle(f, n, length, 0);
        }
      }
    for (int type : new int[] {cBondTypeSingle, cBondTypeDouble}) {
      Molecule f = edge(24, type, 0, false);
      assertTrue(f.addRing(14, -3, 6, false, 24));
      cycle(f, 6, 24, type == cBondTypeDouble ? 1 : 0);
    }
    Molecule benzene = new Molecule();
    assertTrue(benzene.addRing(0, 0, 6, true, 24));
    cycle(benzene, 6, 24, 3);
  }

  @Test
  void sharedAlkene() {
    for (int i = 0; i < 16; i++)
      for (boolean reverse : new boolean[] {false, true}) {
        Molecule m = edge(24, cBondTypeDouble, Math.PI * i / 8, reverse);
        assertTrue(m.addRingToBond(0, 6, true, 24));
        cycle(m, 6, 24, PIN ? 4 : 3);
        assertEquals(cBondTypeDouble, m.getBondType(0));
        ExtendedMolecule x = new ExtendedMolecule(m);
        for (int a = 0; a < 2; a++) assertEquals(PIN ? 4 : 3, x.getOccupiedValence(a));
      }
  }

  @Test
  void attachmentLimits() {
    Molecule alkane = edge(24, cBondTypeSingle, 0, false);
    assertTrue(alkane.addRingToAtom(0, 6, true, 24));
    assertEquals(7, alkane.getAllAtoms());
    assertFalse(alkane.addRingToAtom(0, 5, false, 24));
    assertEquals(7, alkane.getAllAtoms());
    Molecule spiro = new Molecule();
    assertTrue(spiro.addRing(0, 0, 5, false, 24));
    assertFalse(spiro.addRingToAtom(0, 6, true, 24));
    assertTrue(spiro.addRingToAtom(0, 5, false, 24));
    assertEquals(9, spiro.getAllAtoms());
    assertEquals(10, spiro.getAllBonds());
    assertFalse(spiro.addRingToBond(0, 6, false, 24));
  }

  @Test
  void substituentVector() {
    for (double theta :
        new double[] {0., Math.PI / 4, Math.PI / 2, -Math.PI / 2, Math.PI, Double.NaN})
      for (boolean reverse : new boolean[] {false, true})
        for (int wedge : new int[] {-1, cBondTypeUp, cBondTypeDown}) {
          Molecule m = edge(24, cBondTypeSingle, Math.PI, false);
          StereoMolecule s = new StereoMolecule();
          s.addAtom(0);
          s.addAtom(8);
          s.setAtomX(1, 2.);
          s.addBond(reverse ? 1 : 0, reverse ? 0 : 1, cBondTypeSingle);
          m.addSubstituent(s, 0, theta, wedge);
          double a = Double.isNaN(theta) ? Math.PI / 2 : theta;
          assertEquals(3, m.getAllAtoms());
          assertEquals(8, m.getAtomicNo(2));
          assertEquals(2 + 24 * Math.sin(a), m.getAtomX(2), 1e-11);
          assertEquals(-3 + 24 * Math.cos(a), m.getAtomY(2), 1e-11);
          assertEquals(m.getAtomX(2), s.getAtomX(1), 0.);
          assertEquals(m.getAtomY(2), s.getAtomY(1), 0.);
          assertEquals(wedge < 0 ? cBondTypeSingle : wedge, m.getBondType(1));
          if (wedge >= 0) assertTrue(m.isStereoBond(1, 0));
        }
  }

  @Test
  void multipleBondSelfMatch() {
    for (String s : new String[] {"C=N", "CC=N", "C#N", "CC#N", "N#N", "N=N", "N=O"}) {
      ExtendedMolecule m = graph(s);
      for (int b = 0; b < m.getBonds(); b++)
        assertEquals(PIN && m.getBondOrder(b) > 1, m.isAmideTypeBond(b), s);
    }
  }

  @Test
  void amideControls() {
    for (String s : new String[] {"CC(=O)N", "CC(=S)N", "CC(=N)N", "CC(=O)NC", "CS(=O)(=O)N"}) {
      ExtendedMolecule m = graph(s);
      assertFalse(m.isAmideTypeBond(0));
      assertTrue(m.isAmideTypeBond(s.startsWith("CS") ? 3 : 2));
      if (s.equals("CC(=N)N")) assertTrue(m.isAmideTypeBond(1));
    }
    ExtendedMolecule amide = graph("CC(=O)NC");
    assertTrue(amide.isFlatNitrogen(3));
    assertTrue(amide.isStabilizedAtom(0));
    assertFalse(amide.isPyramidalBridgeHead(3));
    assertFalse(graph("CCN").isAmideTypeBond(1));
    assertTrue(graph("C=CC").isAllylicAtom(2));
    assertEquals(1, graph("CCCC").getRotatableBondCount());
    assertTrue(graph("CC#N").isPseudoRotatableBond(0));
  }

  @Test
  void aromaticMode() {
    for (String s : new String[] {"n1ccccc1", "O=C1C=CC=CN1", "O=C1NCCCN1", "c1ccccc1"}) {
      ExtendedMolecule m = graph(s);
      for (boolean daylight : new boolean[] {false, true, false, true}) {
        m.setDaylightAromaticityMode(daylight);
        m.ensureHelperArrays(cHelperRings);
        boolean hetero = s.startsWith("n") || (daylight && s.equals("O=C1C=CC=CN1"));
        for (int b = 0; b < m.getBonds(); b++) {
          assertEquals(hetero && m.isRingBond(b), m.isHeteroAromaticBond(b), s);
          if (!s.startsWith("O")) assertTrue(m.isDelocalizedBond(b));
        }
        for (int a = 0; a < m.getAtoms(); a++) {
          assertEquals(hetero && m.isRingAtom(a), m.isHeteroAromaticAtom(a), s);
          if (!s.startsWith("O")) assertTrue(m.isDelocalizedAtom(a));
        }
      }
    }
  }

  @Test
  void excludedNeighbours() {
    ExtendedMolecule m = graph("FC(Cl)Br");
    m.setAtomQueryFeature(0, cAtomQFExcludeGroup, true);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(3, m.getConnAtoms(1));
    assertEquals(1, m.getExcludedNeighbourCount(1));
    assertEquals(2, m.getNotExcludedConnAtoms(1));
    assertEquals(3, m.getNonHydrogenNeighbourCount(1));
    assertEquals(2, m.getOccupiedValence(1));
    m.validateAtomQueryFeatures();
    m.validateBondQueryFeatures();
    Molecule base = m;
    assertTrue(base.removeQueryFeatures());
    assertFalse(base.removeQueryFeatures());
    m.ensureHelperArrays(cHelperRings);
    assertEquals(3, m.getAtoms());
    assertEquals(0, m.getExcludedNeighbourCount(0));
    ExtendedMolecule d = graph("[2H]CO");
    assertEquals(2, d.getNotExcludedConnAtoms(1));
    assertEquals(1, d.getNonHydrogenNeighbourCount(1));
  }

  @Test
  void lowLevelConstruction() throws Exception {
    ExtendedMolecule x = new ExtendedMolecule(4, 4);
    Molecule m = x;
    m.setAllAtoms(2);
    m.setAtomicNo(0, 6);
    m.setAtomicNo(1, 8);
    m.setAtomX(1, 2.);
    m.setAllBonds(1);
    m.setBondAtom(0, 0, 0);
    m.setBondAtom(1, 0, 1);
    m.setBondType(0, cBondTypeDouble);
    x.ensureHelperArrays(cHelperRings);
    assertEquals(2, x.getConnBondOrder(0, 0));
    assertTrue(x.supportsImplicitHydrogen(0));
    assertEquals(-1, x.getImplicitHigherValence(0, false));
    assertEquals(2, x.getFreeValence(0));
    assertEquals(0, x.getLowestFreeValence(1));
    assertFalse(x.normalizeAmbiguousBonds());
    x.validate();
    // Only restore the same helper bits after an unchanged atom count.
    m.setAllAtoms(2);
    m.setHelperValidity(cHelperRings);
    assertEquals(2, x.getConnBondOrder(1, 0));
    m.setBondQueryFeature(0, cBondTypeSingle | cBondTypeDouble, true);
    m.adaptBondTypeToQueryFeatures(0);
    assertEquals(cBondTypeSingle, m.getBondType(0));
    assertEquals(
        cBondTypeSingle | cBondTypeDouble, m.getBondQueryFeatures(0) & cBondQFAllBondTypes);
    x.ensureHelperArrays(cHelperRings);
    assertEquals(1, x.getConnBondOrder(0, 0));
  }

  @Test
  @SuppressWarnings("deprecation")
  void copyAndClear() {
    ExtendedMolecule empty = new ExtendedMolecule();
    assertNull(empty.getChiralText());
    ExtendedMolecule x = graph("CCO");
    Molecule m = x;
    m.setName("copy");
    m.setChirality(cChiralityRacemic);
    m.setAtomCIPParity(0, cAtomCIPParitySorP);
    m.setBondCIPParity(0, cBondCIPParityEorP);
    assertEquals(cAtomCIPParitySorP, m.getAtomCIPParity(0));
    assertEquals(cBondCIPParityEorP, m.getBondCIPParity(0));
    m.copyMoleculeProperties(empty);
    assertEquals("copy", empty.getName());
    assertEquals(cChiralityRacemic, empty.getChirality());
    assertEquals(0, empty.getAllAtoms());
    ExtendedMolecule copy = x.getCompactCopy();
    assertEquals(3, copy.getMaxAtoms());
    assertEquals(2, copy.getMaxBonds());
    copy.setAtomicNo(2, 7);
    assertEquals(8, m.getAtomicNo(2));
    m.deleteMolecule();
    assertEquals(0, m.getAllBonds());
    assertEquals(0, m.getAllAtoms());
    assertNull(m.getName());
    assertEquals(3, copy.getAllAtoms());
  }

  @Test
  void elements() {
    Set<Integer> organic = Set.of(1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 52, 53);
    for (int z = 1; z <= 118; z++) {
      ExtendedMolecule x = new ExtendedMolecule();
      x.addAtom(z);
      Molecule m = x;
      assertEquals(organic.contains(z), m.isPurelyOrganic());
      // The static policy also accepts Ge.
      assertEquals(organic.contains(z) || z == 32, Molecule.isAtomicNoOrganic(z));
      assertEquals(Set.of(3, 11, 19, 37, 55, 87).contains(z), x.isAlkaliMetal(0));
      assertEquals(Set.of(4, 12, 20, 38, 56, 88).contains(z), x.isEarthAlkaliMetal(0));
      assertEquals(Set.of(7, 15, 33).contains(z), x.isNitrogenFamily(0));
      assertEquals(Set.of(8, 16, 34, 52, 84).contains(z), x.isChalcogene(0));
      assertEquals(Set.of(9, 17, 35, 53, 85).contains(z), x.isHalogene(0));
      if (Molecule.isAtomicNoTransitionMetal(z)) assertTrue(Molecule.isAtomicNoMetal(z));
    }
    Molecule m = new Molecule();
    int n = m.addAtom(Molecule.getAtomicNoFromLabel("N"));
    int fe = m.addAtom(Molecule.getAtomicNoFromLabel("Fe"));
    assertTrue(Molecule.isAtomicNoTransitionMetal(26));
    assertEquals(cBondTypeMetalLigand, m.suggestBondType(n, fe));
    assertFalse(m.isPurelyOrganic());
  }
}
