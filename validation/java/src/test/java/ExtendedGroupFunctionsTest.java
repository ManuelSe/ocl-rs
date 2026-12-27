import static com.actelion.research.chem.ExtendedMoleculeFunctions.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import java.util.function.*;
import org.junit.jupiter.api.Test;

class ExtendedGroupFunctionsTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(87);
    StereoMolecule m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static void orders(String s, Consumer<StereoMolecule> check) {
    StereoMolecule m = mol(s);
    Random r = new Random(119);
    for (int a = 0; a < m.getAtoms(); a++) m.setAtomMapNo(a, a + 1, false);
    for (int step = 0; step < 4; step++) {
      if (step > 0) {
        for (int a = m.getAtoms() - 1; a > 0; a--) m.swapAtoms(a, r.nextInt(a + 1));
        for (int b = m.getBonds() - 1; b > 0; b--) m.swapBonds(b, r.nextInt(b + 1));
      }
      m.ensureHelperArrays(step % 2 == 0 ? cHelperRings : cHelperCIP);
      check.accept(m);
    }
  }

  private static void members(
      String s,
      BiPredicate<StereoMolecule, Integer> pred,
      ToIntFunction<StereoMolecule> count,
      Integer... sites) {
    Set<Integer> expected = Set.of(sites);
    orders(
        s,
        m -> {
          Set<Integer> actual = new HashSet<>();
          for (int i = 0; i < m.getAtoms(); i++)
            if (pred.test(m, i)) actual.add(m.getAtomMapNo(i) - 1);
          assertEquals(expected, actual, s);
          assertEquals(expected.size(), count.applyAsInt(m), s);
        });
  }

  private static void cyano(String s, Integer... sites) {
    members(
        s,
        ExtendedMoleculeFunctions::isCyanoN,
        ExtendedMoleculeFunctions::getNumCyanoGroups,
        sites);
  }

  @Test
  void cyanoControls() {
    cyano("CC#N", 2);
    cyano("N#CC#N", 0, 3);
    cyano("[C-]#N", 1);
    cyano("CC#[N+]C");
    cyano("C=N");
    cyano("CN");
    cyano("CC#C");
  }

  @Test
  void terminalCarbon() throws Exception {
    cyano("N#N", PIN ? new Integer[] {0, 1} : new Integer[] {});
    cyano("C[N+]#[C-]", PIN ? new Integer[] {} : new Integer[] {1});
    cyano("[C-]#[N+]C", PIN ? new Integer[] {} : new Integer[] {1});
    cyano("N#CC[N+]#[C-]", PIN ? new Integer[] {0} : new Integer[] {0, 3});
    StereoMolecule raw = new StereoMolecule();
    raw.addAtom(6);
    raw.addAtom(7);
    raw.addAtom(6);
    raw.addBond(0, 1, cBondTypeSingle);
    raw.addBond(1, 2, cBondTypeTriple);
    raw.ensureHelperArrays(cHelperRings);
    assertEquals(PIN ? 0 : 1, getNumCyanoGroups(raw));
    MoleculeStandardizer.standardize(raw, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
    raw.ensureHelperArrays(cHelperRings);
    assertEquals(1, raw.getAtomCharge(1));
    assertEquals(-1, raw.getAtomCharge(2));
    assertEquals(PIN ? 0 : 1, getNumCyanoGroups(raw));
  }

  private static void carboxy(String s, Integer... sites) {
    members(
        s, ExtendedMoleculeFunctions::isCarboxyC, ExtendedMoleculeFunctions::getNumCarboxy, sites);
  }

  @Test
  void carbonylControls() {
    for (String s :
        new String[] {"CO", "CC=O", "CC(=O)C", "CC(=O)N", "CC(=O)S", "C=C(O)C", "OC(O)C", "O=C=O"})
      carboxy(s);
  }

  @Test
  void oxygenPair() {
    Integer[] one = PIN ? new Integer[] {} : new Integer[] {1};
    for (String s :
        new String[] {
          "O=CO", "CC(=O)O", "CC(=O)[O-]", "CC(=O)OC", "OC(=O)c1ccccc1", "O=C1OCCC1", "CC(=O)O[2H]"
        }) carboxy(s, one);
    carboxy("OC(=O)C(=O)O", PIN ? new Integer[] {} : new Integer[] {1, 3});
    carboxy("CC(=O)OC(=O)C", PIN ? new Integer[] {} : new Integer[] {1, 4});
    // Motif convention, not a test for a titratable acid.
    for (String s : new String[] {"COC(=O)OC", "COC(=O)N"})
      carboxy(s, PIN ? new Integer[] {} : new Integer[] {2});
  }

  private static void alcohol(String s, Integer... sites) {
    members(
        s,
        ExtendedMoleculeFunctions::isAlcoholicOxygen,
        ExtendedMoleculeFunctions::getNumAlcoholicOxygen,
        sites);
  }

  @Test
  void carbonylOxygen() {
    alcohol("CC=O", PIN ? new Integer[] {2} : new Integer[] {});
    alcohol("O=Cc1ccccc1", PIN ? new Integer[] {0} : new Integer[] {});
    alcohol("CC(=O)C", PIN ? new Integer[] {2} : new Integer[] {});
    alcohol("OCC(=O)C", PIN ? new Integer[] {0, 3} : new Integer[] {0});
  }

  @Test
  void hydroxylPolicy() {
    alcohol("CCO", 2);
    alcohol("OCCO", 0, 3);
    alcohol("CC(C)(C)O", 4);
    alcohol("CC(=O)O");
    alcohol("CC(=O)[O-]");
    alcohol("COC");
    alcohol("O");
    // Characterize the pre-existing single-bond heuristic.
    alcohol("Oc1ccccc1", 0);
    alcohol("C=CO", 2);
    alcohol("CC[O-]", 2);
    alcohol("[2H]OCC");
    alcohol("CC(O)O");
    assertTrue(isEtherOxygenAtAromatic(mol("COc1ccccc1"), 1));
    assertFalse(isEtherOxygenAtAromatic(mol("COC"), 1));
  }

  private static void iso(String s, int expected) {
    orders(s, m -> assertEquals(expected, getNumIsopropyl(m), s));
  }

  @Test
  void branchControls() {
    for (String s :
        new String[] {
          "C", "CCC", "CCCC", "CC(C)(C)O", "CC(C)(C)C", "CC(O)CC", "CC(=C)C", "CC1CC1", "c1ccccc1"
        }) iso(s, 0);
  }

  @Test
  void isopropylSites() {
    for (String s :
        new String[] {
          "CC(C)O",
          "CC(C)N",
          "CC(C)Cl",
          "CC(C)C",
          "CC(C)CC",
          "CC(C)c1ccccc1",
          "[2H]C(C)(C)O",
          "[3H]CC(C)O",
          "[13CH3]C(C)O"
        }) iso(s, PIN ? 0 : 1);
    iso("CC(C)C(C)C", PIN ? 0 : 2);
    iso("CC(C)OC(C)C", PIN ? 0 : 2);
    iso("c1ccncc1", PIN ? 1 : 0);
    iso("n1ccncc1", PIN ? 2 : 0);
  }

  private static void ring(String s, int c, int n, int aromatic, int hetero) {
    orders(
        s,
        m -> {
          assertEquals(c, getNumAliphaticRingAtoms(m, 6), s);
          assertEquals(n, getNumAliphaticRingAtoms(m, 7), s);
          assertEquals(aromatic, getNumAromaticAtoms(m));
          assertEquals(hetero, getNumHeteroAromaticAtoms(m));
        });
  }

  @Test
  void ringControls() {
    ring("CCCN", 0, 0, 0, 0);
    ring("C1CCCCC1", 6, 0, 0, 0);
    ring("C1=CCCCC1", 6, 0, 0, 0);
    ring("N1CCCCC1", 5, 1, 0, 0);
    ring("C1CC2CCC1C2", 7, 0, 0, 0);
  }

  @Test
  void ringAromaticity() {
    ring("c1ccccc1", PIN ? 6 : 0, 0, 6, 0);
    ring("c1ccncc1", PIN ? 5 : 0, PIN ? 1 : 0, 6, 1);
    ring("c1ccc2CCCCc2c1", PIN ? 10 : 4, 0, 6, 0);
    ring("c1ccccc1.N1CCCCC1", PIN ? 11 : 5, 1, 6, 0);
  }

  @Test
  void sulfurAndCharge() {
    members(
        "CSCCSC",
        ExtendedMoleculeFunctions::isThioEther,
        ExtendedMoleculeFunctions::getNumThioEther,
        1,
        4);
    members(
        "CS(=O)C",
        ExtendedMoleculeFunctions::isThioEther,
        ExtendedMoleculeFunctions::getNumThioEther);
    members(
        "CS(=O)(=O)O",
        ExtendedMoleculeFunctions::isSulfoxyGroup,
        ExtendedMoleculeFunctions::getNumSulfOxyGroups,
        1);
    members(
        "CSO",
        ExtendedMoleculeFunctions::isSulfoxyGroup,
        ExtendedMoleculeFunctions::getNumSulfOxyGroups,
        1);
    members(
        "CSC",
        ExtendedMoleculeFunctions::isSulfoxyGroup,
        ExtendedMoleculeFunctions::getNumSulfOxyGroups);
    orders(
        "[NH3+]CC(=O)[O-].[Cl-]",
        m -> {
          assertEquals(-1, getTotalCharge(m));
          assertEquals(3, getNumAtomsCharged(m));
        });
  }

  @Test
  void labels() {
    for (int r = 1; r <= 16; r++) assertEquals("R" + r, Molecule.cAtomLabel[getAtomicNoRGroup(r)]);
    assertThrows(RuntimeException.class, () -> getAtomicNoRGroup(17));
    StereoMolecule m = mol("CCC");
    m.setAtomicNo(0, 0);
    m.setAtomicNo(2, getAtomicNoRGroup(2));
    m.ensureHelperArrays(cHelperRings);
    assertEquals(1, getNumWildcards(m));
    assertTrue(isWildcard(m, 0));
    assertFalse(isWildcard(m, 2));
    assertEquals(1, getNumHeavyAtoms(m));
    assertEquals(3, getNumNonHydrogenAtoms(m));
    assertEquals(0, getNumHeteroAtoms(m));
  }
}
