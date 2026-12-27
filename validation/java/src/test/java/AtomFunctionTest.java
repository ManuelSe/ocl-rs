import static com.actelion.research.chem.AtomFunctionAnalyzer.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mmp.MMPPropertyCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;

class AtomFunctionTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    assertNotNull(m, s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void phosphateCharge() {
    for (String s :
        List.of("[O-]P(=O)(O)O", "OP(=O)(O)[O-]", "COP(=O)(OC)[O-]", "[O-]P(=O)([O-])[O-]")) {
      var m = mol(s);
      for (int i = 0; i < m.getAtoms(); i++)
        if (m.getAtomCharge(i) < 0) {
          assertFalse(isAcidicOxygen(m, i));
          assertTrue(isAcidicOxygen(m, i, false));
          assertTrue(isAcidicOxygenAtPhosphoricAcid(m, i, false));
          assertEquals(PIN, isAcidicOxygenAtPhosphoricAcid(m, i, true));
          assertEquals(PIN, isAcidicOxygenAtPhosphoricAcid(m, i));
        }
    }
  }

  private static void acid(String s, int chargeIgnored, int... sites) {
    var m = mol(s);
    int count = 0;
    for (int i = 0; i < m.getAtoms(); i++) {
      boolean expected = Arrays.binarySearch(sites, i) >= 0;
      assertEquals(expected, isAcidicOxygen(m, i), s + " " + i);
      assertEquals(expected, isAcidicOxygen(m, i, true), s);
      if (isAcidicOxygen(m, i, false)) count++;
      assertEquals(expected && s.contains("P"), isAcidicOxygenAtPhosphoricAcid(m, i), s);
    }
    assertEquals(chargeIgnored, count, s);
  }

  @Test
  void oxygenControls() {
    acid("OP(=O)(O)O", 3, 0, 3, 4);
    acid("CP(=O)(O)O", 2, 3, 4);
    acid("COP(=O)(OC)OC", 0);
    acid("OP(O)O", 0);
    acid("CC(=O)O", 1, 3);
    acid("CC(=O)[O-]", 1);
    acid("OC(=O)O", 2, 0, 3);
    acid("CS(=O)(=O)O", 1, 4);
    acid("CS(=O)O", 0);
    acid("CS(=O)(=O)[O-]", 1);
    acid("C[N+](C)(C)O", 1, 4);
    acid("C[N+](C)(C)[O-]", 1);
    for (String s :
        List.of("NO", "O", "OCC=O", "COC(=O)C", "Oc1ccccc1", "[2H]OC(=O)C", "[3H]OS(=O)(=O)C"))
      acid(s, 0);
  }

  private static void amine(String s, int i, boolean alkyl, boolean aryl, boolean amide) {
    var m = mol(s);
    assertEquals(7, m.getAtomicNo(i));
    assertEquals(alkyl, isAlkylAmine(m, i), s);
    assertEquals(aryl, isArylAmine(m, i), s);
    assertEquals(aryl || alkyl, isAmine(m, i), s);
    assertEquals(amide, isAmide(m, i), s);
  }

  @Test
  void amineHydrogens() {
    for (String s : List.of("N", "[NH4+]", "[NH2-]")) amine(s, 0, PIN, false, false);
    for (String h : List.of("[2H]", "[3H]")) {
      amine(h + "NC", 1, !PIN, false, false);
      amine(h + "N(C)C", 1, !PIN, false, false);
      amine(h + "Nc1ccccc1", 1, false, !PIN, false);
      amine(h + "NC(=O)C", 1, false, false, !PIN);
      amine(h + "NS(=O)(=O)C", 1, false, false, !PIN);
    }
    amine("[2H]N([3H])C", 1, !PIN, false, false);
    assertEquals(PIN ? 0 : 1, ExtendedMoleculeFunctions.getNumAmide(mol("[2H]NC(=O)C")));
    assertEquals(PIN ? 0 : 1, ExtendedMoleculeFunctions.getNumArylAmine(mol("[3H]Nc1ccccc1")));
    assertEquals(
        PIN ? "1" : "0", new MMPPropertyCalculator().getCalculatedValue("Alkyl amines", mol("N")));
  }

  @Test
  void amineControls() {
    for (String s :
        List.of("NC", "N(C)C", "N(C)(C)C", "N1CCCCC1", "NCCO", "NCCF", "[NH3+]C", "[N+](C)(C)(C)C"))
      amine(s, 0, true, false, false);
    for (String s : List.of("Nc1ccccc1", "N(C)c1ccccc1", "N(c1ccccc1)c1ccccc1", "Nc1ncccc1"))
      amine(s, 0, false, true, false);
    for (String s : List.of("NC(=O)C", "NC(=O)N", "N(C)C(=O)C", "NS(=O)(=O)C", "N(c1ccccc1)C(=O)C"))
      amine(s, 0, false, false, true);
    for (String s :
        List.of(
            "N#C",
            "N=C",
            "NC(=S)C",
            "NN",
            "NO",
            "NCO",
            "NCF",
            "NC=C",
            "n1ccccc1",
            "[nH]1cccc1",
            "N(CO)c1ccccc1")) amine(s, 0, false, false, false);
    amine("[2H]N", 1, false, false, false);
    amine("[2H]NO", 1, false, false, false);
    amine("[2H]NC(=S)C", 1, false, false, false);
    assertEquals(2, ExtendedMoleculeFunctions.getNumAmide(mol("NC(=O)N")));
    assertEquals("1", new MMPPropertyCalculator().getCalculatedValue("Alkyl amines", mol("CN")));
  }

  private static void basic(String s, int i, boolean defaultValue, boolean ignoringCharge) {
    var m = mol(s);
    assertEquals(7, m.getAtomicNo(i), s);
    assertEquals(defaultValue, isBasicNitrogen(m, i), s);
    assertEquals(defaultValue, isBasicNitrogen(m, i, true), s);
    assertEquals(ignoringCharge, isBasicNitrogen(m, i, false), s);
  }

  @Test
  void basicHydrogens() {
    for (String h : List.of("[2H]", "[3H]")) {
      for (String s : List.of("N", "NC", "N(C)C")) basic(h + s, 1, !PIN, !PIN);
      basic(h + "[N+](C)(C)C", 1, false, !PIN);
      basic(h + "[NH+](C)C", 1, false, !PIN);
      basic(h + "Oc1ccncc1", 5, !PIN, !PIN);
    }
    basic("[2H]N([3H])C", 1, !PIN, !PIN);
  }

  @Test
  void chargePolicy() {
    for (String s : List.of("N", "NC", "N(C)C", "NCC[N+](=O)[O-]", "NCCC[NH3+]", "N.C[NH3+]"))
      basic(s, 0, true, true);
    for (String s :
        List.of("[NH4+]", "[NH3+]C", "[NH2+](C)C", "[NH+](C)(C)C", "NC[NH3+]", "NCC[NH3+]"))
      basic(s, 0, false, true);
    basic("[N+](C)(C)(C)C", 0, false, false);
    basic("[NH-]C(=O)C", 0, true, false);
    basic("[2H]NC(=O)C", 1, false, false);
    basic("[3H]Nc1ccccc1", 1, false, false);
    basic("Oc1ccncc1", 4, true, true);
  }

  @Test
  void aromaticInfluences() {
    basic("n1ccccc1", 0, false, false);
    basic("Nc1ccccn1", 6, true, true);
    basic("Nc1cccnc1", 5, false, false);
    basic("Nc1ccncc1", 4, true, true);
    basic("CN(C)c1ccncc1", 6, true, true);
    basic("CC(=O)Nc1ccncc1", 7, false, false);
    basic("Nc1ccc(C=O)cn1", 8, false, false);
    basic("c1cc[nH]c1", 3, false, false);
    basic("c1ncc[nH]1", 1, true, true);
    basic("c1cn[nH]c1", 2, false, false);
    basic("n1cn(C)cc1", 0, true, true);
    basic("Nc1nccnc1", 2, false, false);
    basic("COc1ccncc1", 5, false, false);
  }

  @Test
  void imineAndResonance() {
    for (String s : List.of("N=CC", "N=CN", "N=C(N)N", "N=Cc1ccccc1", "NC=C", "N=C(N(C=O)C=O)N"))
      basic(s, 0, true, true);
    for (String s :
        List.of(
            "N#C",
            "N=CO",
            "N=CS",
            "N=CC=O",
            "N=NC",
            "N(=C)O",
            "N(=C)N",
            "N(=C)NC=O",
            "N=C(c1ccccc1)c1ccccc1",
            "N(=C)c1ccccc1",
            "NC=CC=O",
            "NC=CC=S",
            "NC(=O)C",
            "NC(=S)C",
            "NC(=N)N",
            "NS(=O)(=O)C")) basic(s, 0, false, false);
    basic("NN=C(N)N", 1, true, true);
  }

  private static void nitro(String s, int count, int... members) {
    var m = mol(s);
    int n = 0;
    for (int i = 0; i < m.getAtoms(); i++) {
      boolean member = Arrays.binarySearch(members, i) >= 0;
      assertEquals(member, isMemberOfNitroGroup(m, i), s + " " + i);
      assertEquals(member && m.getAtomicNo(i) == 7, isNitroGroupN(m, i), s);
      if (isNitroGroupN(m, i)) n++;
    }
    assertEquals(count, n, s);
    assertEquals(count, ExtendedMoleculeFunctions.getNumNitroGroupN(m), s);
  }

  @Test
  void nitrites() {
    for (String s : List.of("ON=O", "O=N[O-]", "O=NOC", "O=NOCC"))
      nitro(s, PIN ? 1 : 0, PIN ? new int[] {0, 1, 2} : new int[0]);
    nitro("CON=O", PIN ? 1 : 0, PIN ? new int[] {1, 2, 3} : new int[0]);
  }

  @Test
  void nitroControls() {
    nitro("C[N+](=O)[O-]", 1, 1, 2, 3);
    nitro("CN(=O)=O", 1, 1, 2, 3);
    nitro("O=N=O", 1, 0, 1, 2); // The parser normalizes this spelling to [O-][NH+]=O.
    nitro("[O-][N+](=O)N", 1, 0, 1, 2);
    nitro("[O-][N+](=O)c1ccc([N+]([O-])=O)cc1", 2, 0, 1, 2, 7, 8, 9);
    nitro("CO[N+](=O)[O-]", 1, 1, 2, 3, 4);
    for (String s : List.of("CN=O", "[O-][n+]1ccccc1", "C[N+]([O-])(C)C", "NC(=O)O", "O=[N+]=O"))
      nitro(s, 0);
  }

  @Test
  void localChargesAndAcidBasePairs() {
    for (String s : List.of("[N-]=[N+]=[N-]", "C[N+](=O)[O-]", "C[N+](C)(C)[O-]", "CCO")) {
      var m = mol(s);
      for (int i = 0; i < m.getAtoms(); i++) assertFalse(hasUnbalancedAtomCharge(m, i), s);
    }
    for (String s : List.of("[NH3+]CC(=O)[O-]", "[Na+].[Cl-]", "[NH3+][NH3+]")) {
      var m = mol(s);
      for (int i = 0; i < m.getAtoms(); i++)
        assertEquals(m.getAtomCharge(i) != 0, hasUnbalancedAtomCharge(m, i), s);
    }
    for (String s : List.of("NCC(=O)O", "CN.CC(=O)O", "NCCS(=O)(=O)O"))
      assertTrue(isAmphiphilic(mol(s)), s);
    for (String s :
        List.of("[NH3+]CC(=O)[O-]", "NCC(=O)[O-]", "[NH3+]CC(=O)O", "CC(=O)O", "CN", "CC(=O)N"))
      assertFalse(isAmphiphilic(mol(s)), s);
  }

  private static StereoMolecule query(int z, boolean exclude, int... list) {
    var m = new StereoMolecule();
    m.addAtom(z);
    m.setAtomList(0, list.clone(), exclude);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void properties(
      StereoMolecule m,
      boolean negative,
      boolean positive,
      boolean metal,
      boolean transition,
      boolean organic) {
    assertEquals(negative, m.isElectronegative(0));
    assertEquals(positive, m.isElectropositive(0));
    assertEquals(metal, m.isMetalAtom(0));
    assertEquals(transition, m.isTransitionMetalAtom(0));
    assertEquals(organic, m.isOrganicAtom(0));
  }

  @Test
  void inclusionLists() {
    properties(query(6, false, 7, 8), !PIN, false, false, false, true);
    properties(query(26, false, 7, 8), !PIN, false, false, false, !PIN);
    properties(query(6, false, 11, 12), false, !PIN, !PIN, false, false);
    properties(query(6, false, 26, 27), false, !PIN, !PIN, !PIN, false);
    for (String s : List.of("CC", "CN")) {
      var m = mol(s);
      m.setAtomList(1, new int[] {8, 7});
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(PIN && s.equals("CC") ? 0 : 1, getNegativeNeighbourCount(m, 0));
    }
  }

  @Test
  void listControls() {
    properties(query(7, false, 7, 8), true, false, false, false, true);
    properties(query(7, false, 6, 7), false, false, false, false, true);
    properties(query(26, false, 11, 26), false, true, true, false, false);
    properties(query(26, false, 7, 26), false, false, false, false, false);
    properties(query(7, true, 7, 8), false, false, false, false, false);
    properties(query(26, true, 26, 27), false, false, false, false, false);
    var any = mol("N");
    any.setAtomQueryFeature(0, Molecule.cAtomQFAny, true);
    properties(any, false, false, false, false, false);
    for (int[] list : new int[][] {{7, 8}, {11, 12}, {26, 27}, {6, 7}, {7, 26}})
      for (int z : new int[] {6, 7, 26}) {
        var q = query(z, false, list);
        for (int t : new int[] {6, 7, 8, 11, 12, 26, 27}) {
          var target = new StereoMolecule();
          target.addAtom(t);
          var search = new SSSearcher();
          search.setMol(q, target);
          assertEquals(
              Arrays.binarySearch(list, t) >= 0,
              search.isFragmentInMolecule(),
              z + " " + t + Arrays.toString(list));
        }
      }
    assertEquals(4, getNegativeNeighbourCount(mol("C(F)(Cl)(Br)I"), 0));
    assertEquals(2, getNegativeNeighbourCount(mol("C(=O)N"), 0));
    assertEquals(0, getNegativeNeighbourCount(mol("C[Na]"), 0));
  }

  private static Map<Integer, List<Object>> profile(StereoMolecule m) {
    Map<Integer, List<Object>> result = new TreeMap<>();
    for (int i = 0; i < m.getAtoms(); i++)
      assertNull(
          result.put(
              m.getAtomMapNo(i),
              List.of(
                  m.getAtomicNo(i),
                  m.getAtomMass(i),
                  m.getAtomCharge(i),
                  getNegativeNeighbourCount(m, i),
                  isAlkylAmine(m, i),
                  isArylAmine(m, i),
                  isAmine(m, i),
                  isAmide(m, i),
                  hasUnbalancedAtomCharge(m, i),
                  isMemberOfNitroGroup(m, i),
                  isNitroGroupN(m, i),
                  isAcidicOxygen(m, i),
                  isAcidicOxygen(m, i, false),
                  isAcidicOxygenAtPhosphoricAcid(m, i),
                  isAcidicOxygenAtPhosphoricAcid(m, i, false),
                  isBasicNitrogen(m, i),
                  isBasicNitrogen(m, i, false))));
    return result;
  }

  @Test
  void mappedPermutationsAndHelpers() {
    var rng = new Random(51421);
    for (String s :
        List.of(
            "NCC(=O)O",
            "Nc1ccc(C=O)cn1",
            "C[N+](=O)[O-]",
            "COP(=O)(OC)[O-]",
            "c1ncc[nH]1",
            "NCCC[NH3+]",
            "[2H]N([3H])C",
            "NN=C(N)N",
            "CON=O",
            "CS(=O)(=O)N",
            "NCC[N+]([O-])(C)C")) {
      var original = mol(s);
      for (int i = 0; i < original.getAtoms(); i++) original.setAtomMapNo(i, i + 1, false);
      String code = original.getIDCode();
      var observed = profile(original);
      for (int helper :
          new int[] {Molecule.cHelperRings, Molecule.cHelperParities, Molecule.cHelperCIP}) {
        var m = new StereoMolecule(original);
        for (int i = m.getAllAtoms() - 1; i > 0; i--) m.swapAtoms(i, rng.nextInt(i + 1));
        for (int i = m.getAllBonds() - 1; i > 0; i--) m.swapBonds(i, rng.nextInt(i + 1));
        m.ensureHelperArrays(helper);
        assertEquals(observed, profile(m), s);
        assertEquals(isAmphiphilic(original), isAmphiphilic(m), s);
        assertEquals(code, m.getIDCode(), s);
      }
    }
  }
}
