import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.Set;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class StereoIdentityTest {
  private static StereoMolecule molecule(String smiles) {
    StereoMolecule m = Runner.parse(smiles);
    assertNotNull(m);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String code(String smiles) {
    String s = molecule(smiles).getIDCode();
    assertNotNull(s);
    return s;
  }

  private static StereoMolecule decode(String idcode) {
    assertNotNull(idcode);
    StereoMolecule m = new IDCodeParser().getCompactMolecule(idcode);
    assertNotNull(m);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(idcode, m.getIDCode());
    return m;
  }

  @Test
  void tetrahedralPermutationOrbit() {
    // Descending CIP priority. An odd permutation reverses the interpretation of @.
    String[] ligands = {"I", "Br", "Cl", "F"};
    String s = code("I[C@](Br)(Cl)F");
    String r = code("I[C@@](Br)(Cl)F");
    assertNotEquals(s, r);
    int n = 0;
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++)
        for (int c = 0; c < 4; c++)
          for (int d = 0; d < 4; d++) {
            int[] order = {a, b, c, d};
            if (IntStream.of(order).distinct().count() != 4) continue;
            int inversions = 0;
            for (int i = 0; i < 4; i++)
              for (int j = 0; j < i; j++) if (order[j] > order[i]) inversions++;
            for (int mirror = 0; mirror < 2; mirror++) {
              boolean isS = (inversions + mirror) % 2 == 0;
              String marker = mirror == 0 ? "@" : "@@";
              var m =
                  molecule(
                      ligands[a]
                          + "[C"
                          + marker
                          + "]("
                          + ligands[b]
                          + ")("
                          + ligands[c]
                          + ")"
                          + ligands[d]);
              assertEquals(1, m.getStereoCenterCount());
              assertEquals(isS ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(1));
              assertEquals(isS ? s : r, m.getIDCode());
              checkMappedRoundTrip(m);
              n++;
            }
          }
    assertEquals(48, n);
  }

  private static void checkMappedRoundTrip(StereoMolecule m) {
    var decoded = decode(m.getIDCode());
    int[] indices = m.getCanonizer().getGraphIndexes();
    int[] order = m.getCanonizer().getGraphAtoms();
    assertEquals(m.getAtoms(), decoded.getAtoms());
    assertEquals(m.getBonds(), decoded.getBonds());
    assertEquals(m.getAtoms(), IntStream.of(indices).distinct().count());
    for (int i = 0; i < m.getAtoms(); i++) {
      int k = indices[i];
      assertEquals(i, order[k]);
      assertEquals(m.getAtomicNo(i), decoded.getAtomicNo(k));
      assertEquals(m.getAtomMass(i), decoded.getAtomMass(k));
      assertEquals(m.getAtomCharge(i), decoded.getAtomCharge(k));
      assertEquals(m.getAtomCIPParity(i), decoded.getAtomCIPParity(k));
    }
    for (int i = 0; i < m.getBonds(); i++) {
      int k = decoded.getBond(indices[m.getBondAtom(0, i)], indices[m.getBondAtom(1, i)]);
      assertTrue(k >= 0);
      assertEquals(m.getBondOrder(i), decoded.getBondOrder(k));
      assertEquals(m.getBondCIPParity(i), decoded.getBondCIPParity(k));
    }
  }

  @Test
  void isotopeChargeAndFragmentIdentity() {
    String a = "[Na+].N[C@@H]([13CH3])C(=O)[O-]";
    assertEquals(code(a), code("N[C@@H]([13CH3])C(=O)[O-].[Na+]"));
    assertNotEquals(code(a), code("[Na+].N[C@@H](C)C(=O)[O-]"));
    assertNotEquals(code(a), code("[Na+].N[C@@H]([13CH3])C(=O)O"));
    assertNotEquals(code(a), code("[Na+].N[C@H]([13CH3])C(=O)[O-]"));
    checkMappedRoundTrip(molecule(a));
  }

  @Test
  void mesoAndDiastereomerRelations() {
    var meso = molecule("C[C@H](Cl)[C@H](Cl)C");
    var rr = molecule("C[C@@H](Cl)[C@H](Cl)C");
    var ss = molecule("C[C@H](Cl)[C@@H](Cl)C");
    assertEquals(cChiralityMeso, meso.getChirality() & ~cChiralityIsomerCountMask);
    assertEquals(meso.getIDCode(), code("C[C@@H](Cl)[C@@H](Cl)C"));
    assertEquals(3, Set.of(rr.getIDCode(), ss.getIDCode(), meso.getIDCode()).size());
    for (int i : new int[] {1, 3}) {
      assertEquals(cAtomCIPParityRorM, rr.getAtomCIPParity(i));
      assertEquals(cAtomCIPParitySorP, ss.getAtomCIPParity(i));
    }
    assertNotEquals(meso.getAtomCIPParity(1), meso.getAtomCIPParity(3));
    checkMappedRoundTrip(meso);
    checkMappedRoundTrip(rr);
    checkMappedRoundTrip(ss);
  }

  @Test
  void geometricParityWithReversedTraversal() {
    var e = molecule("F/C=C/Cl");
    var z = molecule("F/C=C\\Cl");
    var unknown = molecule("FC=CCl");
    assertEquals(cBondCIPParityEorP, e.getBondCIPParity(e.getBond(1, 2)));
    assertEquals(cBondCIPParityZorM, z.getBondCIPParity(z.getBond(1, 2)));
    assertEquals(cBondParityUnknown, unknown.getBondParity(unknown.getBond(1, 2)));
    assertEquals(e.getIDCode(), code("Cl\\C=C\\F"));
    assertEquals(z.getIDCode(), code("Cl/C=C\\F"));
    assertEquals(3, Set.of(e.getIDCode(), z.getIDCode(), unknown.getIDCode()).size());
    checkMappedRoundTrip(e);
    checkMappedRoundTrip(z);
    checkMappedRoundTrip(unknown);
  }

  @Test
  void alleneTerminalExchange() {
    var left = molecule("OC(Cl)=[C@]=C(C)F");
    var right = molecule("OC(Cl)=[C@@]=C(C)F");
    assertTrue(left.isCentralAlleneAtom(3));
    assertEquals(1, left.getStereoCenterCount());
    assertEquals(
        Set.of(cAtomCIPParityRorM, cAtomCIPParitySorP),
        Set.of(left.getAtomCIPParity(3), right.getAtomCIPParity(3)));
    assertNotEquals(left.getIDCode(), right.getIDCode());
    assertEquals(left.getIDCode(), code("ClC(O)=[C@@]=C(C)F"));
    assertEquals(left.getIDCode(), code("ClC(O)=[C@]=C(F)C"));
    assertNotEquals(left.getIDCode(), code("OC(Cl)=C=C(C)F"));
    checkMappedRoundTrip(left);
    checkMappedRoundTrip(right);
  }

  @Test
  void symmetryAndUndefinedStereo() {
    var m = molecule("CC(C)(C)C");
    m.ensureHelperArrays(cHelperSymmetrySimple);
    assertEquals(0, m.getStereoCenterCount());
    for (int atom : new int[] {2, 3, 4})
      assertEquals(m.getSymmetryRank(0), m.getSymmetryRank(atom));
    assertNotEquals(m.getSymmetryRank(0), m.getSymmetryRank(1));
    assertEquals(code("CC(C)(C)C"), code("C(C)(C)(C)C"));
    var undefined = molecule("FC(Cl)(Br)I");
    assertEquals(cAtomParityUnknown, undefined.getAtomParity(1));
    assertTrue(undefined.isAtomStereoCenter(1));
    assertEquals(
        3, Set.of(undefined.getIDCode(), code("F[C@](Cl)(Br)I"), code("F[C@@](Cl)(Br)I")).size());
    assertEquals(cAtomParityNone, molecule("FC(Cl)(Br)Br").getAtomParity(1));
    var raw = new IDCodeParser(false).getCompactMolecule(undefined.getIDCode());
    int index = undefined.getCanonizer().getGraphIndexes()[1];
    // Unspecified parity is omitted from the IDCode payload.
    assertEquals(cAtomParityNone, raw.getAtomParity(index));
    raw.ensureHelperArrays(cHelperCIP);
    assertEquals(cAtomParityUnknown, raw.getAtomParity(index));
    checkMappedRoundTrip(undefined);
  }

  private static StereoMolecule group(String smiles, int type, int a, int b) {
    var m = molecule(smiles);
    m.getIDCode(); // Prime cache before changing ESR.
    m.setAtomESR(1, type, a);
    m.setAtomESR(3, type, b);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void enhancedStereoPartitions() {
    String a = "C[C@H](Cl)[C@H](F)Br";
    String b = "C[C@@H](Cl)[C@@H](F)Br";
    String c = "C[C@H](Cl)[C@@H](F)Br";
    assertNotEquals(code(a), code(b));
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      String together = group(a, type, 0, 0).getIDCode();
      assertEquals(together, group(a, type, 4, 4).getIDCode());
      assertEquals(together, group(b, type, 0, 0).getIDCode());
      assertNotEquals(together, group(c, type, 0, 0).getIDCode());
      String apart = group(a, type, 0, 1).getIDCode();
      assertEquals(apart, group(c, type, 1, 0).getIDCode());
      assertNotEquals(together, apart);
      for (String id : new String[] {together, apart}) {
        var restored = decode(id);
        int[] centers =
            IntStream.range(0, restored.getAtoms()).filter(restored::isAtomStereoCenter).toArray();
        assertEquals(2, centers.length);
        for (int i : centers) assertEquals(type, restored.getAtomESRType(i));
        assertEquals(
            id.equals(together),
            restored.getAtomESRGroup(centers[0]) == restored.getAtomESRGroup(centers[1]));
      }
    }
    assertEquals(
        3,
        Set.of(
                code(a),
                group(a, cESRTypeAnd, 0, 0).getIDCode(),
                group(a, cESRTypeOr, 0, 0).getIDCode())
            .size());
    assertNotEquals(
        new Canonizer(group(a, cESRTypeOr, 0, 0), Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS)
            .getIDCode(),
        new Canonizer(group(b, cESRTypeOr, 0, 0), Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS)
            .getIDCode());
  }

  @Test
  void coordinateFreeParityRecovery() {
    var source = molecule("I[C@](Br)(Cl)F");
    String id = source.getIDCode();
    var raw = new IDCodeParser(false).getCompactMolecule(id);
    int center = source.getCanonizer().getGraphIndexes()[1];
    for (int i = 0; i < raw.getAllAtoms(); i++) {
      assertEquals(0.0, raw.getAtomX(i));
      assertEquals(0.0, raw.getAtomY(i));
      assertEquals(0.0, raw.getAtomZ(i));
    }
    for (int i = 0; i < raw.getAllBonds(); i++) assertFalse(raw.isStereoBond(i));
    assertTrue(Set.of(cAtomParity1, cAtomParity2).contains(raw.getAtomParity(center)));
    assertNull(raw.getIDCode());
    assertNull(raw.getIDCoordinates());
    raw.ensureHelperArrays(cHelperCIP);
    for (var m :
        new StereoMolecule[] {
          raw, decode(id), new IDCodeParser(false).getCompactMolecule(id, source.getIDCoordinates())
        }) {
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(4, m.getBonds());
      for (int i = 0; i < m.getBonds(); i++) {
        double length = m.getBondLength(i);
        assertTrue(Double.isFinite(length) && length > 0);
      }
      for (int i = 0; i < m.getAtoms(); i++) assertEquals(0.0, m.getAtomZ(i));
      assertTrue(IntStream.range(0, m.getBonds()).anyMatch(m::isStereoBond));
      assertEquals(cAtomCIPParitySorP, m.getAtomCIPParity(center));
      assertEquals(id, m.getIDCode());
    }
  }
}
