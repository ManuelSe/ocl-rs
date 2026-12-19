import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class AxialTest {
  // Two benzene rings. The left plane is XY, the right one is rotated around +X.
  private static StereoMolecule biaryl(double angle, int... substituents) {
    var m = new StereoMolecule();
    for (int i = 0; i < 12; i++) m.addAtom(6);
    for (int ring = 0; ring < 2; ring++) {
      int base = ring * 6;
      for (int i = 0; i < 6; i++) {
        position(m, base + i, ring, i, 1.4, angle);
        m.addBond(base + i, base + (i + 1) % 6, i % 2 == 0 ? cBondTypeDouble : cBondTypeSingle);
      }
    }
    m.addBond(0, 6, cBondTypeSingle);
    for (int j = 0; j < 4; j++)
      if (substituents[j] != 0) {
        int i = j % 2 == 0 ? 1 : 5;
        int site = m.addAtom(substituents[j]);
        position(m, site, j / 2, i, 2.9, angle);
        m.addBond(6 * (j / 2) + i, site, cBondTypeSingle);
      }
    return m;
  }

  private static void position(
      StereoMolecule m, int atom, int ring, int i, double r, double theta) {
    double phi = i * Math.PI / 3;
    double x = (ring == 0 ? -1 : 1) * (2.15 - r * Math.cos(phi));
    double lateral = r * Math.sin(phi);
    m.getAtomCoordinates(atom)
        .set(x, lateral * Math.cos(ring * theta), lateral * Math.sin(ring * theta));
  }

  private static int axis(StereoMolecule m) {
    m.ensureHelperArrays(cHelperCIP);
    var candidates = IntStream.range(0, m.getBonds()).filter(m::isBINAPChiralityBond).toArray();
    assertEquals(1, candidates.length);
    int b = candidates[0];
    assertEquals(1, m.getBondOrder(b));
    assertFalse(m.isRingBond(b));
    assertFalse(m.isAromaticBond(b));
    for (int i = 0; i < 2; i++) {
      int atom = m.getBondAtom(i, b);
      assertTrue(m.isAromaticAtom(atom));
      assertEquals(b, m.findBINAPChiralityBond(atom));
    }
    return b;
  }

  private static String check(StereoMolecule m, int expected) {
    int b = axis(m);
    assertTrue(Set.of(cBondParityEor1, cBondParityZor2).contains(m.getBondParity(b)));
    assertEquals(expected, m.getBondCIPParity(b));
    return Objects.requireNonNull(m.getIDCode());
  }

  @Test
  void axialHandedness() {
    Set<String> ids = new HashSet<>();
    for (int sign : new int[] {1, -1}) {
      int expected = sign > 0 ? cBondCIPParityEorP : cBondCIPParityZorM;
      var m = biaryl(sign * Math.PI / 2, 35, 17, 53, 9);
      String id = check(m, expected);
      ids.add(id);
      assertEquals(id, check(biaryl(sign * Math.PI / 3, 35, 17, 53, 9), expected));
      assertEquals(id, check(biaryl(-sign * Math.PI / 2, 17, 35, 53, 9), expected));
      var decoded = new IDCodeParser().getCompactMolecule(id);
      assertEquals(id, check(decoded, expected));
      assertTrue(IntStream.range(0, decoded.getBonds()).anyMatch(decoded::isStereoBond));
      var restored = new IDCodeParser(false).getCompactMolecule(id, m.getIDCoordinates());
      assertEquals(id, check(restored, expected));
      assertTrue(restored.is3D());
    }
    assertEquals(2, ids.size());
  }

  @Test
  void stericEligibilityAndSymmetry() {
    var free = biaryl(Math.PI / 2, 35, 0, 53, 0);
    free.ensureHelperArrays(cHelperCIP);
    assertFalse(free.isBINAPChiralityBond(free.getBond(0, 6)));
    assertEquals(cBondParityNone, free.getBondParity(free.getBond(0, 6)));
    check(biaryl(Math.PI / 2, 35, 17, 53, 0), cBondCIPParityEorP);
    Set<String> symmetric = new HashSet<>();
    for (int sign : new int[] {1, -1}) {
      var m = biaryl(sign * Math.PI / 2, 35, 35, 53, 9);
      assertEquals(cBondParityNone, m.getBondParity(axis(m)));
      symmetric.add(m.getIDCode());
    }
    assertEquals(1, symmetric.size());
  }

  @Test
  void ambiguousTorsion() {
    Set<String> ids = new HashSet<>();
    for (double angle : new double[] {0, .1, -.1, Math.PI - .1}) {
      var m = biaryl(angle, 35, 17, 53, 9);
      assertEquals(cBondParityUnknown, m.getBondParity(axis(m)));
      ids.add(m.getIDCode());
    }
    assertEquals(1, ids.size());
    assertFalse(ids.contains(check(biaryl(.4, 35, 17, 53, 9), cBondCIPParityEorP)));
  }

  record Fixture(
      String id, String skeleton, int center, String swapped, String priority, String symmetric) {}

  private static String tetra(String input, int atom, int expected) {
    var m = Runner.parse(input);
    assertNotNull(m, input);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(expected, m.getAtomCIPParity(atom), input);
    assertEquals(expected == cAtomCIPParityNone ? 0 : 1, m.getStereoCenterCount());
    return m.getIDCode();
  }

  @Test
  void deeperPriority() throws Exception {
    var fixtures =
        new Gson().fromJson(Files.readString(Path.of("../axial/cip.json")), Fixture[].class);
    Set<String> seen = new HashSet<>();
    for (var f : fixtures) {
      assertTrue(seen.add(f.id));
      assertFalse(f.priority.isBlank());
      String s = tetra(f.skeleton, f.center, cAtomCIPParitySorP);
      assertEquals(s, tetra(f.swapped, f.center, cAtomCIPParitySorP));
      String r = tetra(f.skeleton.replace("@", "@@"), f.center, cAtomCIPParityRorM);
      assertNotEquals(s, r);
      assertEquals(r, tetra(f.swapped.replace("@@", "@"), f.center, cAtomCIPParityRorM));
      assertEquals(
          tetra(f.symmetric, f.center, cAtomCIPParityNone),
          tetra(f.symmetric.replace("@", "@@"), f.center, cAtomCIPParityNone));
    }
    assertEquals(Set.of("remote-halogens", "carbonyl", "triple"), seen);
  }

  @Test
  void transformedAndRenumbered() {
    for (int sign : new int[] {1, -1}) {
      var m = biaryl(sign * Math.PI / 2, 35, 17, 53, 9);
      int expected = sign > 0 ? cBondCIPParityEorP : cBondCIPParityZorM;
      String id = check(m, expected);
      for (int i = 0; i < m.getAllAtoms(); i++) {
        double x = m.getAtomX(i), y = m.getAtomY(i), z = m.getAtomZ(i);
        m.setAtomX(i, y + 4);
        m.setAtomY(i, z - 2);
        m.setAtomZ(i, x + 1);
      }
      assertEquals(id, check(m, expected));
      for (int i = 0; i < m.getAllAtoms(); i++) {
        m.swapAtoms(0, i);
        m.swapBonds(0, i);
        assertEquals(id, check(m, expected));
      }
      for (int i = 0; i < m.getAllAtoms(); i++) m.setAtomX(i, -m.getAtomX(i));
      int mirror = sign > 0 ? cBondCIPParityZorM : cBondCIPParityEorP;
      assertNotEquals(id, check(m, mirror));
      assertEquals(check(biaryl(-sign * Math.PI / 2, 35, 17, 53, 9), mirror), m.getIDCode());
    }
  }

  @Test
  void axialCollections() {
    Set<String> identities = new HashSet<>();
    for (int type : new int[] {cESRTypeAbs, cESRTypeAnd}) {
      var m = biaryl(Math.PI / 2, 35, 17, 53, 9);
      m.setBondESR(axis(m), type, type == cESRTypeAbs ? -1 : 0);
      int b = axis(m);
      assertEquals(type, m.getBondESRType(b));
      String id = m.getIDCode();
      identities.add(id);
      var flat = new IDCodeParser().getCompactMolecule(id);
      assertEquals(type, flat.getBondESRType(axis(flat)));
      String text = new MolfileV3Creator(flat, false).getMolfile();
      String label = type == cESRTypeAbs ? "STEABS" : "STERAC1";
      assertTrue(text.contains("MDLV30/" + label + " BONDS=(1 " + (axis(flat) + 1) + ")"), text);
      var d = new StereoMolecule();
      assertTrue(new MolfileParser().parse(d, text));
      assertEquals(type, d.getBondESRType(axis(d)));
      assertEquals(id, d.getIDCode());
    }
    assertEquals(2, identities.size());
  }

  @Test
  void axialOrDiscrepancy() {
    for (int required :
        new int[] {cHelperParities, cHelperCIP, cHelperSymmetrySimple, cHelperAll}) {
      var m = biaryl(Math.PI / 2, 35, 17, 53, 9);
      int b = axis(m);
      String abs = m.getIDCode();
      int parity = m.getBondParity(b);
      assertTrue(Set.of(cBondParityEor1, cBondParityZor2).contains(parity));
      m.setBondESR(b, cESRTypeOr, 0);
      assertEquals(cESRTypeOr, m.getBondESRType(b));
      assertEquals(0, m.getBondESRGroup(b));
      m.ensureHelperArrays(cHelperRings);
      assertEquals(cESRTypeOr, m.getBondESRType(b));
      m.ensureHelperArrays(required);
      assertEquals(parity, m.getBondParity(b));
      // axial-001. Preserve the pinned failure until a fix has been reviewed.
      assertEquals(cESRTypeAbs, m.getBondESRType(b));
      assertEquals(-1, m.getBondESRGroup(b));
      assertEquals(abs, m.getIDCode());
    }
  }
}
