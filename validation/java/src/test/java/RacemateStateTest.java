import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RacemateStateTest {
  private static final boolean PIN = true;
  private static final int[] LEVELS = {
    cHelperParities, cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity
  };

  private static StereoMolecule parse(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(91);
    return p.parseMolecule(s);
  }

  private static StereoMolecule chain(int mask) {
    StringBuilder s = new StringBuilder("F");
    String[] groups = {"Cl", "Br", "I", "N"};
    for (int i = 0; i < 4; i++)
      s.append(((mask & (1 << i)) == 0 ? "[C@H](" : "[C@@H](") + groups[i] + ")");
    return parse(s + "O");
  }

  private static void partition(Map<Integer, String> classes, int label, String id) {
    if (classes.containsKey(label)) assertEquals(classes.get(label), id);
    else {
      assertFalse(classes.containsValue(id));
      classes.put(label, id);
    }
  }

  private static void racemic(StereoMolecule m, int centers) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(cChiralityRacemic, m.getChirality());
    assertEquals(centers, m.getStereoCenterCount());
    assertArrayEquals(new int[] {centers}, m.getESRGroupMemberCounts()[cESRTypeAnd]);
    assertArrayEquals(new int[] {0}, m.getESRGroupMemberCounts()[cESRTypeOr]);
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.isAtomStereoCenter(i)) assertEquals(cESRTypeAnd, m.getAtomESRType(i));
  }

  @Test
  void warmRequest() throws Exception {
    for (int level : LEVELS) {
      Map<Integer, String> classes = new HashMap<>();
      for (int mask = 0; mask < 16; mask++) {
        var m = chain(mask);
        m.ensureHelperArrays(level);
        assertEquals(cChiralityKnownEnantiomer, m.getChirality());
        String before = m.getIDCode();
        var ranks = m.getCanonizer();
        m.setToRacemate();
        m.ensureHelperArrays(level);
        assertEquals(PIN, ranks == m.getCanonizer());
        assertEquals(PIN, before.equals(m.getIDCode()));
        assertEquals(PIN ? cChiralityKnownEnantiomer : cChiralityRacemic, m.getChirality());
        assertEquals(PIN ? cESRTypeAbs : cESRTypeAnd, m.getAtomESRType(1));
        String file = new MolfileCreator(m).getMolfile();
        assertEquals(PIN ? '1' : '0', file.lines().toList().get(3).charAt(14));
        var reread = new MolfileParser().getCompactMolecule(file);
        assertEquals(m.getIDCode(), reread.getIDCode());
        // A different helper request forces another stereo calculation.
        m.ensureHelperArrays(
            level == cHelperSymmetrySimple
                ? cHelperSymmetryStereoHeterotopicity
                : cHelperSymmetrySimple);
        racemic(m, 4);
        m.validate();
        partition(classes, Math.min(mask, mask ^ 15), m.getIDCode());
      }
      assertEquals(8, classes.size());
    }
  }

  @Test
  void coldConversion() throws Exception {
    for (boolean swap : List.of(false, true)) {
      Map<Integer, String> classes = new HashMap<>();
      for (int mask = 0; mask < 16; mask++) {
        var m = chain(mask);
        if (swap) {
          m.swapAtoms(0, 7);
          m.swapBonds(0, 5);
        }
        m.invalidateHelperArrays(cHelperBitsStereo);
        m.setToRacemate();
        m.ensureHelperArrays(cHelperParities);
        m.validate();
        racemic(m, 4);
        String id = m.getIDCode();
        partition(classes, Math.min(mask, mask ^ 15), id);
        var back = new IDCodeParser().getCompactMolecule(id);
        racemic(back, 4);
        assertEquals(id, back.getIDCode());
        assertEquals(
            id,
            new MolfileParser().getCompactMolecule(new MolfileCreator(m).getMolfile()).getIDCode());
      }
      assertEquals(8, classes.size());
    }
  }

  // Each equal label denotes one independent group inversion. The lexicographically
  // smallest representative has the highest-index bit of every group cleared.
  private static int representative(int mask, int[] labels) {
    for (int i = 3; i >= 0; i--) {
      boolean highest = true;
      for (int j = i + 1; j < 4; j++) if (labels[i] == labels[j]) highest = false;
      if (highest && (mask & (1 << i)) != 0)
        for (int j = 0; j <= i; j++) if (labels[j] == labels[i]) mask ^= 1 << j;
    }
    return mask;
  }

  private static void memberships(StereoMolecule m, int[] labels, int[] types) {
    for (int i = 0; i < 4; i++) {
      int a = 2 * i + 1;
      assertEquals(types[i], m.getAtomESRType(a));
      assertTrue(m.getAtomESRGroup(a) >= 0);
      for (int j = 0; j < i; j++) {
        int b = 2 * j + 1;
        assertEquals(
            labels[i] == labels[j],
            types[i] == types[j] && m.getAtomESRGroup(a) == m.getAtomESRGroup(b));
      }
    }
  }

  @Test
  void relativeGroups() {
    int changed = 0;
    for (int code = 0; code < 81; code++) {
      Map<Integer, String> first = new HashMap<>(), second = new HashMap<>();
      int[] role = new int[4], labels = new int[4], types = new int[4];
      for (int i = 0, n = code; i < 4; i++, n /= 3) {
        role[i] = n % 3;
        // On the pin, AND sites become independent and OR sites join ABS sites.
        labels[i] = PIN ? (role[i] == 1 ? i + 1 : 0) : role[i];
        types[i] = !PIN && role[i] == 2 ? cESRTypeOr : cESRTypeAnd;
      }
      for (int mask = 0; mask < 16; mask++) {
        var m = chain(mask);
        for (int i = 0; i < 4; i++)
          if (role[i] != 0) m.setAtomESR(2 * i + 1, role[i] == 1 ? cESRTypeAnd : cESRTypeOr, 0);
        m.invalidateHelperArrays(cHelperBitsStereo);
        m.setToRacemate();
        m.ensureHelperArrays(cHelperCIP);
        memberships(m, labels, types);
        int rep = representative(mask, labels);
        String id = m.getIDCode();
        partition(first, rep, id);
        m.setToRacemate();
        m.invalidateHelperArrays(cHelperBitsStereo);
        m.ensureHelperArrays(cHelperCIP);
        if (PIN)
          assertArrayEquals(new int[] {1, 1, 1, 1}, m.getESRGroupMemberCounts()[cESRTypeAnd]);
        else memberships(m, labels, types);
        partition(second, PIN ? 0 : rep, m.getIDCode());
        if (!id.equals(m.getIDCode())) changed++;
      }
      assertEquals(16 >> Arrays.stream(labels).distinct().count(), first.size());
      assertEquals(PIN ? 1 : first.size(), second.size());
    }
    assertEquals(PIN ? 1152 : 0, changed);
  }

  @Test
  void coordinateFree() {
    Map<Integer, String> classes = new HashMap<>();
    for (int mask = 0; mask < 16; mask++) {
      var m = new IDCodeParser(false).getCompactMolecule(chain(mask).getIDCode());
      assertNull(m.getIDCode());
      m.setToRacemate();
      m.ensureHelperArrays(cHelperCIP);
      racemic(m, 4);
      partition(classes, Math.min(mask, mask ^ 15), m.getIDCode());
    }
    assertEquals(8, classes.size());
  }

  @Test
  void achiralAndUnknown() {
    for (String s : List.of("CCO", "C[C@H](O)[C@H](O)C", "CC(F)Cl", "F/C=C/Cl", "F/C=C\\Cl")) {
      var m = parse(s);
      m.ensureHelperArrays(cHelperCIP);
      int before = m.getChirality();
      String id = m.getIDCode();
      m.invalidateHelperArrays(cHelperBitsStereo);
      m.setToRacemate();
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(id, m.getIDCode());
      assertEquals(before, m.getChirality());
      assertArrayEquals(new int[] {0}, m.getESRGroupMemberCounts()[cESRTypeAnd]);
    }
    var mixed = parse("C[C@H](O)C(F)Br");
    mixed.invalidateHelperArrays(cHelperBitsStereo);
    mixed.setToRacemate();
    mixed.ensureHelperArrays(cHelperCIP);
    assertEquals(cChiralityUnknown, mixed.getChirality());
    assertEquals(cESRTypeAnd, mixed.getAtomESRType(1));
    assertEquals(cESRTypeAbs, mixed.getAtomESRType(3));
    assertEquals(cAtomParityUnknown, mixed.getAtomParity(3));
  }

  @Test
  void alleneAxis() {
    Set<String> before = new HashSet<>(), after = new HashSet<>();
    for (int t : new int[] {cBondTypeUp, cBondTypeDown}) {
      var m = new StereoMolecule();
      int[] x = {-1, 0, 1, -2, 2}, y = {0, 0, 0, -1, 1};
      for (int i = 0; i < 5; i++) {
        m.addAtom(i == 3 ? 9 : i == 4 ? 17 : 6);
        m.setAtomX(i, x[i]);
        m.setAtomY(i, y[i]);
      }
      m.addBond(0, 1, 2);
      m.addBond(1, 2, 2);
      m.addBond(0, 3, t);
      m.addBond(2, 4, 1);
      before.add(m.getIDCode());
      m.invalidateHelperArrays(cHelperBitsStereo);
      m.setToRacemate();
      racemic(m, 1);
      assertEquals(cESRTypeAnd, m.getAtomESRType(1));
      after.add(m.getIDCode());
    }
    assertEquals(2, before.size());
    assertEquals(1, after.size());
  }
}
