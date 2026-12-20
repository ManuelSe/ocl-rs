import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CipAuditTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;
  private static final int E = cBondCIPParityEorP, Z = cBondCIPParityZorM;

  private static StereoMolecule read(String input) {
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(input);
    assertNotNull(m, input);
    m.ensureHelperArrays(cHelperCIP);
    assertFalse(m.isFragment());
    return m;
  }

  private static String tetra(String a, String b, int expected) {
    var m = read("Cl[C@](F)(" + a + ")" + b);
    var swapped = read("Cl[C@@](F)(" + b + ")" + a);
    var inverted = read("Cl[C@@](F)(" + a + ")" + b);
    assertEquals(1, m.getStereoCenterCount());
    assertEquals(expected, m.getAtomCIPParity(1), a + " vs " + b);
    assertEquals(expected, swapped.getAtomCIPParity(1));
    assertEquals(expected == S ? R : S, inverted.getAtomCIPParity(1));
    String id = m.getIDCode();
    assertEquals(id, swapped.getIDCode());
    assertNotEquals(id, inverted.getIDCode());
    m.swapAtoms(0, 2);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(expected, m.getAtomCIPParity(1));
    assertEquals(id, m.getIDCode());
    return id;
  }

  private static void alkene(String a, String b, int expected) {
    // F and a are opposite for two forward slashes. Cl and a are on the same side.
    for (String slash : List.of("/", "\\")) {
      var m = read("F/C(Cl)=C(" + slash + a + ")" + b);
      int bond = m.getBond(1, 3);
      assertEquals(2, m.getBondOrder(bond));
      assertEquals(
          slash.equals("/") ? expected : (expected == Z ? E : Z), m.getBondCIPParity(bond));
    }
  }

  private static String geometry(int mass, int expected) {
    // Positive oriented volume in priority order Cl, F, CH2OH, CH3 gives S.
    int[][] xyz = {{1, 1, 1}, {0, 0, 0}, {1, -1, -1}, {-1, 1, -1}, {-2, 1, -1}, {-1, -1, 1}};
    var m = new StereoMolecule();
    for (int n : new int[] {17, 6, 9, 6, 8, 6}) m.addAtom(n);
    for (int i = 0; i < 6; i++) {
      m.setAtomX(i, xyz[i][0]);
      m.setAtomY(i, xyz[i][1]);
      m.setAtomZ(i, xyz[i][2]);
      if (i != 1) m.addBond(i, i == 4 ? 3 : 1, cBondTypeSingle);
    }
    if (mass != 0) {
      m.setAtomMass(3, mass);
      m.setAtomMass(5, 25 - mass);
    }
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(expected, m.getAtomCIPParity(1));
    return m.getIDCode();
  }

  @Test
  void isotopeControls() {
    assertEquals(geometry(0, S), tetra("CO", "C", S));
    assertEquals(geometry(13, S), tetra("[13CH2]O", "[12CH3]", S));
    tetra("[13CH3]", "[12CH3]", S);
    tetra("C[13CH3]", "C[12CH3]", S);
    tetra("[13CH2][12CH3]", "[12CH2][13CH3]", S);
    alkene("CO", "C", Z);
    alkene("[13CH3]", "[12CH3]", Z);
    assertEquals(0, read("Cl[C@](F)([13CH3])[13CH3]").getStereoCenterCount());
  }

  @Test
  void isotopeBeforeConstitution() {
    // cip-001. O,H,H beats H,H,H under Rule 1a. The pin prematurely applies Rule 2.
    int atom = R, bond = E;
    assertEquals(geometry(12, atom), tetra("[12CH2]O", "[13CH3]", atom));
    tetra("CO", "[13CH3]", atom);
    tetra("[12CH2]CCO", "[13CH2]CC", atom);
    alkene("[12CH2]O", "[13CH3]", bond);
    var m = read("Cl[C@](F)(CO)C");
    int drawn = m.getAtomParity(1);
    for (int mass : new int[] {12, 13, 0}) {
      m.setAtomMass(3, mass);
      m.setAtomMass(5, mass == 0 ? 0 : 25 - mass);
      m.ensureHelperArrays(cHelperAll);
      int expected = mass == 12 ? atom : S;
      assertEquals(drawn, m.getAtomParity(1));
      assertEquals(expected, m.getAtomCIPParity(1));
      assertEquals(geometry(mass, expected), m.getIDCode());
    }
  }

  private static final String D2 = "C([2H])([2H])", T2 = "C([3H])([3H])";

  @Test
  void hydrogenControls() {
    assertEquals(tetra("CCO", "CC", S), tetra("CCO", "C([H])([H])C", S));
    tetra(D2 + "C", "CC", S);
    tetra(T2 + "C", D2 + "C", S);
    tetra(D2 + "CO", D2 + "C", S);
    tetra("[13CH2]CO", D2 + "C", S);
    alkene(D2 + "CO", D2 + "C", Z);
    assertEquals(S, read("Br[C@](Cl)([3H])[2H]").getAtomCIPParity(1));
    assertEquals(R, read("Br[C@](Cl)([2H])[3H]").getAtomCIPParity(1));
    for (String isotope : List.of("[2H]", "[3H]")) {
      assertEquals(S, read("Br[C@H](Cl)" + isotope).getAtomCIPParity(1));
      assertEquals(R, read("Br[C@@H](Cl)" + isotope).getAtomCIPParity(1));
    }
    assertEquals(0, read("Br[C@H](Cl)[H]").getStereoCenterCount());
  }

  @Test
  void hydrogenAsChild() {
    // cip-002. D and T are hydrogen during the atomic-number comparison.
    int atom = R, bond = E;
    for (String heavy : List.of(D2, T2)) {
      tetra("CCO", heavy + "C", atom);
      tetra("CCCCO", heavy + "CCC", atom);
      alkene("CCO", heavy + "C", bond);
    }
    // Two premature tie breaks favor the same arm. Correcting either alone is insufficient.
    tetra("[12CH2]CO", "[13C]([2H])([2H])C", atom);
  }

  @Test
  void roundedMassLimit() {
    // The existing isotope pass cannot distinguish natural elements tied after rounding.
    assertEquals(12, cRoundedMass[6]);
    assertEquals(79, cRoundedMass[35]);
    int direct = R;
    for (String[] pair :
        List.of(
            new String[] {"Cl[C@](F)([12CH3])C", "Cl[C@](F)(C)[12CH3]"},
            new String[] {"[81Br][C@](Br)([79Br])F", "[81Br][C@]([79Br])(Br)F"},
            new String[] {"Cl[C@](F)(C[12CH3])CC", "Cl[C@](F)(CC)C[12CH3]"})) {
      int expected = pair[0].contains("C[12CH3]") ? cAtomCIPParityProblem : direct;
      var a = read(pair[0]);
      var b = read(pair[1]);
      assertNotEquals(a.getIDCode(), b.getIDCode());
      for (var m : List.of(a, b)) {
        assertEquals(expected, m.getAtomCIPParity(1));
        assertEquals(
            expected == cAtomCIPParityProblem, m.getCanonizer().hasCIPParityDistinctionProblem());
      }
    }
  }

  @Test
  void enantiomorphicArms() {
    var ids = new HashSet<String>();
    for (String mark : List.of("@", "@@")) {
      String reverse = mark.equals("@") ? "@@" : "@";
      var m = read("C[C@H](F)[C" + mark + "H](Cl)[C@H](F)C");
      var mirror = read("C[C@@H](F)[C" + reverse + "H](Cl)[C@@H](F)C");
      assertEquals(S, m.getAtomCIPParity(1));
      assertEquals(R, m.getAtomCIPParity(5));
      assertEquals(R, mirror.getAtomCIPParity(1));
      assertEquals(S, mirror.getAtomCIPParity(5));
      for (var x : List.of(m, mirror)) {
        assertEquals(3, x.getStereoCenterCount());
        assertTrue(x.isAtomStereoCenter(3));
        assertFalse(x.isAtomParityPseudo(3));
        assertEquals(mark.equals("@") ? S : R, x.getAtomCIPParity(3));
        assertFalse(x.getCanonizer().hasCIPParityDistinctionProblem());
      }
      assertEquals(m.getIDCode(), mirror.getIDCode());
      assertTrue(ids.add(m.getIDCode()));
    }
    var unknown = read("C[C@H](F)C(Cl)[C@H](F)C");
    assertEquals(cAtomParityUnknown, unknown.getAtomParity(3));
    assertEquals(cAtomCIPParityNone, unknown.getAtomCIPParity(3));
    assertFalse(ids.contains(unknown.getIDCode()));
    for (String middle : List.of("C", "[C@H]", "[C@@H]")) {
      var same = read("C[C@H](F)" + middle + "(Cl)[C@@H](F)C");
      assertEquals(2, same.getStereoCenterCount());
      assertEquals(S, same.getAtomCIPParity(1));
      assertEquals(S, same.getAtomCIPParity(5));
      assertEquals(cAtomParityNone, same.getAtomParity(3));
      assertEquals(read("C[C@H](F)C(Cl)[C@@H](F)C").getIDCode(), same.getIDCode());
    }
  }

  @Test
  void alkeneLigands() {
    var ze = read("Br[C@](Cl)(/C=C\\C)/C=C/C");
    var ez = read("Br[C@](Cl)(/C=C/C)/C=C\\C");
    var exchanged = read("Br[C@@](Cl)(/C=C/C)/C=C\\C");
    assertEquals(Z, ze.getBondCIPParity(ze.getBond(3, 4)));
    assertEquals(E, ze.getBondCIPParity(ze.getBond(6, 7)));
    assertEquals(S, ze.getAtomCIPParity(1));
    assertEquals(R, ez.getAtomCIPParity(1));
    assertNotEquals(ze.getIDCode(), ez.getIDCode());
    assertEquals(ze.getIDCode(), exchanged.getIDCode());
    assertEquals(cAtomParityNone, read("Br[C@](Cl)(/C=C/C)/C=C/C").getAtomParity(1));
  }

  @Test
  void relativeDescriptorLimit() {
    // Canonizer.cipComparePriority explicitly leaves Rule 4b as a TODO.
    var a = read("Br[C@](Cl)([C@H](F)[C@H](O)C)[C@@H](F)[C@H](O)C");
    var mirror = read("Br[C@@](Cl)([C@@H](F)[C@@H](O)C)[C@H](F)[C@@H](O)C");
    for (int i : new int[] {3, 5, 8, 10}) {
      assertEquals(i == 8 ? S : R, a.getAtomCIPParity(i));
      assertEquals(i == 8 ? R : S, mirror.getAtomCIPParity(i));
    }
    assertNotEquals(a.getIDCode(), mirror.getIDCode());
    assertEquals(S, a.getAtomCIPParity(1));
    // SS precedes RS just as RR precedes SR. The mirror should therefore have R.
    assertEquals(S, mirror.getAtomCIPParity(1));
    assertFalse(mirror.getCanonizer().hasCIPParityDistinctionProblem());
    var equal = read("Br[C@](Cl)([C@H](F)[C@H](O)C)[C@H](F)[C@H](O)C");
    assertEquals(cAtomParityNone, equal.getAtomParity(1));
  }

  @Test
  void rigidRelativeGroups() {
    String a = "C[C@H]1CC[C@H](C)CC1";
    String b = "C[C@@H]1CC[C@H](C)CC1";
    assertEquals(read(a).getIDCode(), read(a.replace("@", "@@")).getIDCode());
    assertNotEquals(read(a).getIDCode(), read(b).getIDCode());
    var m = read(a + "." + b);
    var c = new Canonizer(m, Canonizer.CREATE_PSEUDO_STEREO_GROUPS);
    assertEquals(0, m.getStereoCenterCount());
    assertEquals(2, c.getPseudoStereoGroupCount());
    assertNotEquals(c.getPseudoTHGroup(1), c.getPseudoTHGroup(9));
    for (int offset : new int[] {0, 8}) {
      assertEquals(c.getPseudoTHGroup(offset + 1), c.getPseudoTHGroup(offset + 4));
      for (int i = offset; i < offset + 8; i++) {
        boolean relative = i == offset + 1 || i == offset + 4;
        assertEquals(relative, m.isAtomParityPseudo(i));
        assertEquals(relative, c.isPseudoTHParity(i));
        assertEquals(relative, c.getPseudoTHGroup(i) > 0);
        assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(i));
      }
    }
    for (int bnd = 0; bnd < m.getBonds(); bnd++) assertEquals(0, c.getPseudoEZGroup(bnd));
  }

  private static String ch(int n, int k) {
    return (n & (1 << k)) == 0 ? "[C@H]" : "[C@@H]";
  }

  @Test
  void interleavedGroups() {
    var abs = new HashSet<String>();
    var normal = new ArrayList<String>();
    var distinguish = new ArrayList<String>();
    for (int mask = 0; mask < 16; mask++) {
      var m =
          read(
              "Cl"
                  + ch(mask, 0)
                  + "(F)"
                  + ch(mask, 1)
                  + "(Br)"
                  + ch(mask, 2)
                  + "(I)"
                  + ch(mask, 3)
                  + "(N)O");
      assertTrue(abs.add(m.getIDCode()));
      int[] centers = {1, 3, 5, 7};
      int[] drawn = Arrays.stream(centers).map(m::getAtomCIPParity).toArray();
      for (int i : centers) m.setAtomESR(i, i % 4 == 1 ? cESRTypeAnd : cESRTypeOr, 3);
      m.ensureHelperArrays(cHelperCIP);
      assertArrayEquals(drawn, Arrays.stream(centers).map(m::getAtomCIPParity).toArray());
      normal.add(m.getIDCode());
      distinguish.add(new Canonizer(m, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS).getIDCode());
      var restored = new IDCodeParser().getCompactMolecule(m.getIDCode());
      restored.ensureHelperArrays(cHelperCIP);
      var map = m.getCanonizer().getGraphIndexes();
      for (int i : centers) {
        assertEquals(i % 4 == 1 ? cESRTypeAnd : cESRTypeOr, restored.getAtomESRType(map[i]));
        assertEquals(
            restored.getAtomESRGroup(map[i]), restored.getAtomESRGroup(map[i > 4 ? i - 4 : i + 4]));
      }
    }
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++) {
        int difference = i ^ j;
        assertEquals(
            Set.of(0, 5, 10, 15).contains(difference), normal.get(i).equals(normal.get(j)));
        assertEquals(
            Set.of(0, 5).contains(difference), distinguish.get(i).equals(distinguish.get(j)));
      }
    assertEquals(4, new HashSet<>(normal).size());
    assertEquals(8, new HashSet<>(distinguish).size());
  }
}
