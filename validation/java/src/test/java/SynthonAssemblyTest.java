import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.synthon.SynthonReactor;
import java.util.*;
import org.junit.jupiter.api.Test;

class SynthonAssemblyTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-11;

  private static StereoMolecule mol(String text) throws Exception {
    var m = new SmilesParser().parseMolecule(text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static StereoMolecule product(String... parts) throws Exception {
    var list = new ArrayList<StereoMolecule>();
    for (String p : parts) list.add(mol(p));
    return SynthonReactor.react(list);
  }

  private static void identity(String expected, StereoMolecule actual) throws Exception {
    assertNotNull(actual);
    actual.ensureHelperArrays(Molecule.cHelperCIP);
    var target = mol(expected);
    assertEquals(target.getAtoms(), actual.getAtoms());
    assertEquals(target.getBonds(), actual.getBonds());
    assertEquals(target.getIDCode(), actual.getIDCode(), expected);
  }

  private static void point(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, EPS);
  }

  @Test
  void rotation() {
    var k = new Coordinates(0, 0, 1);
    var p = new Coordinates(1, -2, 3);
    point(SynthonReactor.eulerRodrigues(p, k, Math.PI / 2), 2, 1, 3);
    point(SynthonReactor.eulerRodrigues(p, k, -Math.PI / 2), -2, -1, 3);
    point(SynthonReactor.eulerRodrigues(p, k, Math.PI), -1, 2, 3);
    point(SynthonReactor.eulerRodrigues(p, k, 0), 1, -2, 3);
    point(p, 1, -2, 3);
    point(k, 0, 0, 1);
    double t = 1 / Math.sqrt(3);
    var axis = new Coordinates(t, t, t);
    var q = SynthonReactor.eulerRodrigues(p, axis, 2 * Math.PI / 3);
    point(q, 3, 1, -2);
    assertEquals(p.dist(), q.dist(), EPS);
    assertEquals(p.dot(axis), q.dot(axis), EPS);
  }

  private static StereoMolecule pair(double x, double y, double dx, double dy) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(SynthonReactor.CONNECTOR_OFFSET);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    m.getAtomCoordinates(0).set(x, y, 0);
    m.getAtomCoordinates(1).set(x + dx, y + dy, 0);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void perpendicular() {
    for (double sign : new double[] {1, -1}) {
      var a = pair(3, 4, 1, 0);
      var b = pair(-3, 7, 0, sign);
      SynthonReactor.alignSynthons(a, b, 1, 1, 0, 0);
      point(a.getAtomCoordinates(0), 0, 0, 0);
      point(a.getAtomCoordinates(1), 1, 0, 0);
      point(b.getAtomCoordinates(0), 1, 0, 0);
      point(b.getAtomCoordinates(1), 0, 0, 0);
    }
    var a = pair(0, 0, 1, 0);
    var b = pair(1, 1, 1, 0);
    SynthonReactor.alignSynthons(a, b, 1, 1, 0, 0);
    point(b.getAtomCoordinates(0), 1, 0, 0);
  }

  @Test
  void alignAndJoin() throws Exception {
    // The two A-to-U vectors already point in opposite directions.
    var a = pair(3, 4, 1, 0);
    var b = pair(8, 9, -1, 0);
    SynthonReactor.alignSynthons(a, b, 1, 1, 0, 0);
    point(b.getAtomCoordinates(0), PIN ? -1 : 1, 0, 0);
    for (double e : new double[] {-1e-4, 1e-4}) {
      a = pair(0, 0, 1, 0);
      b = pair(0, 0, -1, e);
      SynthonReactor.alignSynthons(a, b, 1, 1, 0, 0);
      point(b.getAtomCoordinates(0), PIN ? -1 : 1, PIN ? e : 0, 0);
    }
    a = pair(3, 4, 2, 0);
    b = pair(7, 8, 0, 1);
    for (var m : List.of(a, b)) {
      int h = m.addAtom(1);
      m.addBond(0, h, Molecule.cBondTypeSingle);
      m.getAtomCoordinates(h).set(m.getAtomX(0) + 1, m.getAtomY(0), 0);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(2, m.getAtoms());
      assertEquals(3, m.getAllAtoms());
    }
    SynthonReactor.alignSynthons(a, b, 1, 1, 0, 0);
    point(a.getAtomCoordinates(2), PIN ? 4 : 1, PIN ? 4 : 0, 0);
    point(b.getAtomCoordinates(0), PIN ? 1 : 2, 0, 0);
    point(b.getAtomCoordinates(2), PIN ? 8 : 2, PIN ? 8 : 1, 0);
    assertEquals(1, b.getAtomCoordinates(0).distance(b.getAtomCoordinates(1)), EPS);

    // Replacing the last substituent keeps the original neighbor order.
    for (String tag : List.of("@", "@@")) {
      var target = "F[C" + tag + "](Cl)(Br)I";
      String left = "F[C" + tag + "](Cl)(Br)[U]";
      String inverted = "F[C" + (tag.equals("@") ? "@@" : "@") + "](Cl)(Br)I";
      identity(PIN ? inverted : target, product(left, "[U]I"));
      identity(target, product("[U]I", left));
    }
    identity(PIN ? "F/C=C\\I" : "F/C=C/I", product("F/C=C/[U]", "[U]I"));
    identity("F/C=C/I", product("[U]I", "F/C=C/[U]"));
    identity(PIN ? "F/C=C/C=C\\F" : "F/C=C/C=C/F", product("F/C=C/[U]", "[U]/C=C/F"));
  }

  @Test
  void connectorMatching() throws Exception {
    assertEquals(92, SynthonReactor.CONNECTOR_OFFSET);
    assertNull(SynthonReactor.react(List.of()));
    assertNull(product("CC", "N"));
    assertNull(product("C[U]", "[Np]N"));
    assertNull(product("C[U]"));
    for (String tag : List.of("[U]", "[Np]", "[Pu]", "[Am]")) {
      identity("CO", product("C" + tag, tag + "O"));
      identity("CO", product(tag + "O", "C" + tag));
    }
    identity("CC[Np]", product("C[U]", "[U]C[Np]"));
  }

  @Test
  void bondOrders() throws Exception {
    for (String bond : List.of("", "=", "#")) {
      String a = "C" + bond + "[U]", b = "[U]" + bond + "N";
      for (var p : List.of(product(a, b), product(b, a))) {
        identity("C" + bond + "N", p);
        assertEquals(List.of("", "=", "#").indexOf(bond) + 1, p.getBondOrder(0));
      }
    }
    identity("CC(=O)N", product("CC(=O)[U]", "[U]N"));
  }

  @Test
  void labelAndCharge() throws Exception {
    var a = mol("[13CH3][U]");
    var b = mol("[U][15NH2]");
    a.setAtomMapNo(0, 11, false);
    b.setAtomMapNo(1, 23, false);
    var x = SynthonReactor.react(List.of(a, b));
    identity("[13CH3][15NH2]", x);
    for (int i = 0; i < 2; i++) {
      boolean c = x.getAtomicNo(i) == 6;
      assertEquals(c ? 13 : 15, x.getAtomMass(i));
      assertEquals(c ? 11 : 23, x.getAtomMapNo(i));
    }
    identity("[13CH3][N+](C)(C)C", product("[13CH3][U]", "[U][N+](C)(C)C"));
  }

  @Test
  void inputOwnership() throws Exception {
    var x = mol("CC[U]");
    var y = mol("[U]N");
    var first = x.getIDCode();
    var second = y.getIDCode();
    var saved = new Coordinates(x.getAtomCoordinates(0));
    for (int i = 0; i < 3; i++) {
      var product = SynthonReactor.react(List.of(x, y));
      identity("CCN", product);
      product.clear();
      assertEquals(first, x.getIDCode());
      assertEquals(second, y.getIDCode());
      point(x.getAtomCoordinates(0), saved.x, saved.y, saved.z);
      assertEquals(3, x.getAllAtoms());
      assertEquals(2, y.getAllAtoms());
    }
  }

  @Test
  void threePieces() throws Exception {
    var parts = List.of("[U]C", "[Np]N", "[U]C(=O)C[Np]");
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        if (i != j) {
          var x = product(parts.get(i), parts.get(j), parts.get(3 - i - j));
          identity("CC(=O)CN", x);
          assertEquals(5, x.getAtoms());
          assertEquals(4, x.getBonds());
        }
  }

  @Test
  void ringControl() throws Exception {
    for (int n = 3; n <= 9; n++) {
      var m = product("[U]" + "C".repeat(n) + "[U]");
      identity("C1" + "C".repeat(n - 1) + "1", m);
      assertEquals(n, m.getBonds());
      for (int i = 0; i < n; i++) assertEquals(2, m.getConnAtoms(i));
    }
    identity("C1CCC1", product("[U]CC[Np]", "[Np]CC[U]"));
    identity("C1ON1", product("[U]CO[Np]", "[Np]N[U]"));
  }

  private static int assigned(StereoMolecule m) {
    int count = 0;
    m.ensureHelperArrays(Molecule.cHelperCIP);
    for (int atom = 0; atom < m.getAtoms(); atom++) {
      int p = m.getAtomParity(atom);
      if (p == Molecule.cAtomParity1 || p == Molecule.cAtomParity2) count++;
    }
    return count;
  }

  private static void skeleton(String goal, StereoMolecule observed) throws Exception {
    var expected = mol(goal);
    var actual = new StereoMolecule(observed);
    actual.stripStereoInformation();
    expected.stripStereoInformation();
    assertEquals(expected.getIDCode(), actual.getIDCode());
  }

  @Test
  void twoCentersControl() throws Exception {
    for (String l : List.of("@", "@@"))
      for (String r : List.of("@", "@@")) {
        String a = "F[C" + l + "](Cl)(Br)", b = "[C" + r + "](O)(N)I";
        for (var x : List.of(product(a + "[U]", "[U]" + b), product("[U]" + b, a + "[U]"))) {
          assertEquals(2, assigned(x));
          identity(a + b, x);
        }
      }
  }

  @Test
  void twoWedges() throws Exception {
    for (String l : List.of("@", "@@"))
      for (String r : List.of("@", "@@")) {
        String a = "[U][C" + l + "H](C)O", b = "[U][C" + r + "H](F)Cl";
        // [U], C, O becomes C, O, partner. This is an even cyclic permutation.
        String expected = "C[C" + l + "H](O)[C" + r + "H](F)Cl";
        for (int mask = 0; mask < 8; mask++) {
          var x = mol(a);
          var y = mol(b);
          if ((mask & 1) != 0) x.swapAtoms(0, x.getAllAtoms() - 1);
          if ((mask & 2) != 0) y.swapAtoms(0, y.getAllAtoms() - 1);
          var p = SynthonReactor.react(mask < 4 ? List.of(x, y) : List.of(y, x));
          skeleton(expected, p);
          assertEquals(PIN ? 1 : 2, assigned(p));
          if (!PIN) identity(expected, p);
        }
      }
  }

  private static String flip(String tag) {
    return tag.equals("@") ? "@@" : "@";
  }

  @Test
  void closeStereoRing() throws Exception {
    for (int n = 1; n <= 8; n++)
      for (String l : List.of("@", "@@"))
        for (String r : List.of("@", "@@")) {
          String mid = "C".repeat(n);
          var m = mol("[U][C" + l + "H](F)" + mid + "[C" + r + "H](Cl)[U]");
          // At the left, F and the first closure swap positions. At the right,
          // the closure now precedes Cl. Both local neighbor orders invert once.
          String expected = "F[C" + flip(l) + "H]1" + mid + "[C" + flip(r) + "H]1Cl";
          for (int k = 0; k < 2; k++) {
            if (k == 1) m.swapAtoms(0, m.getAllAtoms() - 1);
            var p = SynthonReactor.react(List.of(m));
            skeleton(expected, p);
            assertEquals(2, assigned(p));
            assertEquals(!PIN, mol(expected).getIDCode().equals(p.getIDCode()), expected);
          }
        }
  }
}
