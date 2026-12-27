import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class InversionRingTest {
  // chirality-004. Known enantiomer despite a half-turn to the mirror.
  private static final boolean PIN = true;
  private static final int MESO = cChiralityMeso + 1;
  private static final int[] ABC = {9, 17, 35};
  private static final int INVERTED = 0b111000;

  // A regular polygon of C atoms with a single halogen above or below
  // each vertex. The same half-word of labels is used on both sides.
  private static StereoMolecule ring(int[] labels, int bits) {
    int n = labels.length * 2;
    double r = .75 / Math.sin(Math.PI / n);
    var m = new StereoMolecule();
    for (int i = 0; i < n; i++) {
      double x = Math.cos(i * 2 * Math.PI / n), y = Math.sin(i * 2 * Math.PI / n);
      int c = m.addAtom(6), halogen = m.addAtom(labels[i % labels.length]);
      m.setAtomX(c, r * x);
      m.setAtomY(c, r * y);
      m.setAtomX(halogen, (r + .7) * x);
      m.setAtomY(halogen, (r + .7) * y);
      m.setAtomZ(halogen, ((bits >> i) & 1) == 1 ? 1.3 : -1.3);
      m.addBond(c, halogen);
    }
    for (int i = 0; i < n; i++) m.addBond(2 * i, 2 * ((i + 1) % n));
    return m;
  }

  private static void classification(StereoMolecule m, int expected) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(expected, m.getChirality());
  }

  private static void verify(boolean inversion) {
    int six = 0, eight = 0;
    var ids = new HashSet<String>();
    int[] elements = {9, 17, 35};
    for (int a : elements)
      for (int b : elements)
        for (int c : elements) {
          if (a == b || b == c || c == a) continue;
          // The only nonidentity symmetry of these decorated cycles is a
          // half-turn. Both ABC and the rotations of AABC lack reflection.
          for (int[] labels :
              new int[][] {{a, b, c}, {a, a, b, c}, {a, b, c, a}, {b, c, a, a}, {c, a, a, b}}) {
            int half = labels.length, n = 2 * half, mask = (1 << half) - 1;
            for (int bits = 0; bits < (1 << n); bits++) {
              boolean opposite = (bits >> half) == (mask ^ (bits & mask));
              if (inversion != opposite) continue;
              if (n == 6) six++;
              else eight++;
              var m = ring(labels, bits);
              int expected = inversion && !PIN ? MESO : cChiralityKnownEnantiomer;
              classification(m, expected);
              assertEquals(n, m.getStereoCenterCount());
              for (int i = 0; i < n; i++) {
                int atom = 2 * i;
                assertEquals(cESRTypeAbs, m.getAtomESRType(atom));
                assertTrue(m.isAtomStereoCenter(atom));
                assertFalse(m.isAtomParityPseudo(atom));
                assertEquals(
                    (bits & (1 << i)) == 0 ? cAtomParity1 : cAtomParity2, m.getAtomParity(atom));
              }
              if (inversion) {
                String id = m.getIDCode();
                ids.add(id);
                var restored = new IDCodeParser().getCompactMolecule(id);
                classification(restored, expected);
                assertEquals(id, restored.getIDCode());
              }
            }
          }
        }
    assertEquals(inversion ? 48 : 336, six);
    assertEquals(inversion ? 384 : 5760, eight);
    if (inversion) assertEquals(4 + 24, ids.size());
  }

  @Test
  void inversionPairs() {
    verify(true);
    var parser = new SmilesParser();
    var m = parser.parseMolecule("[C@@H]1(F)[C@H](Cl)[C@H](Br)[C@@H](F)[C@@H](Cl)[C@H]1(Br)");
    var mirror = parser.parseMolecule("[C@H]1(F)[C@@H](Cl)[C@@H](Br)[C@H](F)[C@H](Cl)[C@@H]1(Br)");
    assertEquals(m.getIDCode(), mirror.getIDCode());
    assertEquals(PIN ? "this enantiomer" : "meso", m.getChiralText());
    assertEquals(m.getChiralText(), mirror.getChiralText());

    var reordered = ring(ABC, INVERTED);
    String code = reordered.getIDCode();
    reordered.swapAtoms(0, 9);
    reordered.swapAtoms(2, 8);
    for (int helper :
        List.of(
            cHelperParities,
            cHelperCIP,
            cHelperSymmetrySimple,
            cHelperSymmetryStereoHeterotopicity)) {
      reordered.ensureHelperArrays(helper);
      assertEquals(code, reordered.getIDCode());
      assertEquals(PIN ? cChiralityKnownEnantiomer : MESO, reordered.getChirality());
    }
  }

  @Test
  void otherConfigurations() {
    verify(false);
    var labelled = ring(ABC, INVERTED);
    labelled.setAtomMass(0, 13);
    classification(labelled, cChiralityKnownEnantiomer);
    var mixture = ring(ABC, 0);
    mixture.addMolecule(ring(ABC, 63));
    classification(mixture, cChiralityKnownEnantiomer);
    var group = ring(ABC, INVERTED);
    group.setAtomESR(0, cESRTypeAnd, 0);
    classification(group, cChiralityEpimers);
    var fragment = ring(ABC, INVERTED);
    fragment.setFragment(true);
    classification(fragment, cChiralityKnownEnantiomer);
    var incomplete =
        new SmilesParser().parseMolecule("C1(F)[C@H](Cl)[C@H](Br)[C@@H](F)[C@@H](Cl)[C@H]1(Br)");
    classification(incomplete, cChiralityUnknown);
  }

  @Test
  void v2000ChiralFlag() {
    for (int bits : new int[] {0, INVERTED}) {
      var original = ring(ABC, bits);
      String text = new MolfileCreator(original).getMolfile();
      String counts = text.lines().skip(3).findFirst().orElseThrow();
      assertTrue(counts.endsWith("V2000"));
      assertEquals("  1", counts.substring(12, 15));
      for (boolean flag : new boolean[] {false, true}) {
        String input =
            flag
                ? text
                : text.replace(counts, counts.substring(0, 12) + "  0" + counts.substring(15));
        var parsed = new MolfileParser().getCompactMolecule(input);
        boolean meso = bits == INVERTED && !PIN;
        boolean racemic = !flag && !meso;
        classification(
            parsed, meso ? MESO : racemic ? cChiralityRacemic : cChiralityKnownEnantiomer);
        for (int i = 0; i < 6; i++)
          assertEquals(racemic ? cESRTypeAnd : cESRTypeAbs, parsed.getAtomESRType(2 * i));
        assertEquals(!racemic, original.getIDCode().equals(parsed.getIDCode()));
      }
    }
  }
}
