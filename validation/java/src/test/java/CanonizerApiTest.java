import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class CanonizerApiTest {
  private static final boolean PIN = true;
  private static final String AXIS = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";

  private static StereoMolecule read(String smiles) {
    var p = new SmilesParser();
    p.setRandomSeed(42);
    return Objects.requireNonNull(p.parseMolecule(smiles));
  }

  @Test
  void rankAndMapping() {
    for (int i = 0; i < 31; i++) {
      assertEquals(i, Canonizer.getNeededBits((1 << i) - 1));
      assertEquals(i + 1, Canonizer.getNeededBits(1 << i));
    }
    var propane = read("CCC");
    var basic = new Canonizer(propane);
    assertNull(basic.getSymmetryRanks());
    assertEquals(-1, basic.getSymmetryRank(0));
    assertEquals("", basic.getEncodedMapping());
    var c = new Canonizer(propane, Canonizer.CREATE_SYMMETRY_RANK);
    assertEquals(c.getSymmetryRank(0), c.getSymmetryRank(2));
    assertNotEquals(c.getSymmetryRank(0), c.getSymmetryRank(1));
    assertSame(c.getSymmetryRanks(), c.getSymmetryRanks());
    assertSame(c.getFinalRank(), c.getFinalRank());
    for (int i = 0; i < 3; i++) assertEquals(c.getSymmetryRank(i), c.getSymmetryRanks()[i]);
    assertArrayEquals(new int[] {1, 2, 3}, Arrays.stream(c.getFinalRank()).sorted().toArray());
    for (String s : List.of("OC(F)Cl", "ClC(F)O", "ClC(O)F", "F[C@H](O)Cl", "FC1CCC1Br.O")) {
      var m = read(s);
      String id = new Canonizer(m).getIDCode();
      for (int a = 0; a < m.getAtoms(); a++) m.setAtomMapNo(a, 128 + a, a % 2 == 0);
      c = new Canonizer(m);
      assertEquals(id, c.getIDCode());
      assertFalse(c.hasCIPParityDistinctionProblem());
      assertSame(c.getGraphAtoms(), c.getGraphAtoms());
      assertSame(c.getGraphIndexes(), c.getGraphIndexes());
      var parser = new IDCodeParser(false);
      var out = parser.getCompactMolecule(id);
      parser.parseMapping(c.getEncodedMapping().getBytes(StandardCharsets.US_ASCII));
      for (int i = 0; i < m.getAtoms(); i++) {
        int a = c.getGraphAtoms()[i];
        assertEquals(i, c.getGraphIndexes()[a]);
        assertEquals(m.getAtomicNo(a), out.getAtomicNo(i));
        assertEquals(128 + a, out.getAtomMapNo(i));
        assertEquals(a % 2 == 0, out.isAutoMappedAtom(i));
      }
    }
  }

  private static void copies(int mode) {
    for (String s : List.of("CO", "C[C@H](O)F", "C/C=C/Cl", "CC.[Na+]", "[13CH3]O")) {
      var m = read(s);
      int n = m.getAllAtoms(), bonds = m.getAllBonds();
      m.addBond(0, m.addAtom(1), cBondTypeSingle);
      var c = new Canonizer(m, mode);
      String id = c.getIDCode();
      for (int h = -1; h <= 1; h++) {
        int flag = h;
        if (PIN && mode != 0) {
          assertThrows(
              NullPointerException.class,
              () -> {
                if (flag < 0) c.getCanMolecule();
                else c.getCanMolecule(flag == 1);
              });
          continue;
        }
        var out = h < 0 ? c.getCanMolecule() : c.getCanMolecule(h == 1);
        assertEquals(n + Math.max(0, h), out.getAllAtoms());
        assertEquals(bonds + Math.max(0, h), out.getAllBonds());
        if (h == 1) assertEquals(1, out.getAtomicNo(n));
        assertEquals(id, new Canonizer(out, mode).getIDCode());
        for (int i = 0; i < n; i++) {
          int a = c.getGraphAtoms()[i];
          assertEquals(m.getAtomicNo(a), out.getAtomicNo(i));
          assertEquals(m.getAtomMass(a), out.getAtomMass(i));
          assertEquals(m.getAtomCharge(a), out.getAtomCharge(i));
          assertNotSame(m.getAtomCoordinates(a), out.getAtomCoordinates(i));
          double x = m.getAtomX(a);
          assertEquals(x, out.getAtomX(i));
          out.setAtomX(i, x + 10);
          assertEquals(x, m.getAtomX(a));
        }
      }
    }
  }

  @Test
  void canonicalCopy() {
    copies(0);
  }

  @Test
  void copyWithoutStereo() {
    copies(Canonizer.NEGLECT_ANY_STEREO_INFORMATION);
  }

  @Test
  void explicitUnknown() {
    var m = read("CC(F)Cl.FC=CCl");
    var c = new Canonizer(m);
    assertEquals(cAtomParityUnknown, c.getTHParity(1));
    assertEquals(cBondParityUnknown, c.getEZParity(4));
    assertFalse(c.isPseudoTHParity(1));
    assertFalse(c.isPseudoEZParity(4));
    c.setUnknownParitiesToExplicitlyUnknown();
    assertTrue(m.isAtomConfigurationUnknown(1));
    assertEquals(cBondTypeCross, m.getBondType(4));
    for (String s :
        List.of("CCO", "C[C@H](F)Cl", "CC(F)C(F)Cl", "C[C@H](F)C(F)Cl", "F/C=C/F", "CC(F)Br")) {
      m = read(s);
      if (s.endsWith("Br")) m.setBondType(0, cBondTypeUp); // tip at methyl
      c = new Canonizer(m);
      String before = c.getIDCode();
      assertFalse(c.setSingleUnknownAsRacemicParity());
      assertEquals(before, new Canonizer(m).getIDCode());
      if (s.endsWith("Br")) assertEquals(cBondTypeUp, m.getBondType(0));
    }
  }

  @Test
  void racemic() {
    for (String s : List.of("CC(F)Cl", "FC=C=CCl", AXIS)) {
      boolean axis = s.equals(AXIS), allene = s.equals("FC=C=CCl");
      for (int level : new int[] {cHelperRings, cHelperParities, cHelperCIP})
        for (boolean cached : new boolean[] {false, true}) {
          var m = read(s);
          m.ensureHelperArrays(level);
          var c = new Canonizer(m);
          String before = new Canonizer(m).getIDCode();
          if (cached) assertEquals(before, c.getIDCode());
          assertTrue(c.setSingleUnknownAsRacemicParity());
          assertFalse(c.setSingleUnknownAsRacemicParity());
          if (axis) {
            assertTrue(m.isBINAPChiralityBond(4));
            assertEquals(cESRTypeAnd, c.getEZESRType(4));
            assertEquals(PIN ? cESRTypeAbs : cESRTypeAnd, m.getBondESRType(4));
            assertEquals(PIN ? cESRTypeAnd : cESRTypeAbs, m.getAtomESRType(4));
          } else {
            int center = allene ? 2 : 1;
            assertEquals(cESRTypeAnd, c.getTHESRType(center));
            assertEquals(cESRTypeAnd, m.getAtomESRType(center));
            assertEquals(0, m.getAtomESRGroup(center));
          }
          String after = c.getIDCode(), fresh = new Canonizer(m).getIDCode();
          assertEquals(PIN && cached, after.equals(before));
          assertEquals(PIN && allene, fresh.equals(before));
          assertEquals(
              !PIN || (allene && cached) || (!allene && !axis && !cached), after.equals(fresh));
        }
    }
  }

  @Test
  void coordinateDefaults() {
    for (boolean spatial : new boolean[] {false, true}) {
      var m = read("CCO");
      if (spatial) m.setAtomZ(1, 2);
      var c = new Canonizer(m);
      var parser = new IDCodeParser(false);
      String text = c.getEncodedCoordinates();
      assertEquals(spatial, parser.coordinatesAreAbsolute(text));
      assertEquals(spatial, parser.coordinatesAre3D(c.getIDCode(), text));
      assertEquals(
          text,
          new Canonizer(m)
              .getEncodedCoordinates(spatial, m.getAtomCoordinates(), spatial ? 16 : 8));
      m.setAtomX(1, m.getAtomX(1) + 3);
      c.invalidateCoordinates();
      assertNotEquals(text, c.getEncodedCoordinates());
      assertEquals(new Canonizer(m).getEncodedCoordinates(), c.getEncodedCoordinates());
    }
  }

  @Test
  void coordinateArguments() {
    var m = read("CNO");
    var parser = new IDCodeParser(false);
    for (boolean abs : new boolean[] {true, false}) {
      var c = new Canonizer(m);
      String first = c.getEncodedCoordinates(abs);
      assertEquals(abs, parser.coordinatesAreAbsolute(first));
      assertEquals(PIN ? abs : !abs, parser.coordinatesAreAbsolute(c.getEncodedCoordinates(!abs)));
      for (int bits : new int[] {12, 16, 8}) {
        String next = new Canonizer(m).getEncodedCoordinates(abs, m.getAtomCoordinates(), bits);
        assertEquals(bits == 8, first.equals(next));
        assertEquals(
            PIN ? first : next, c.getEncodedCoordinates(abs, m.getAtomCoordinates(), bits));
      }
    }
    var alt = m.getCompactCopy().getAtomCoordinates();
    var c = new Canonizer(m);
    String first = c.getEncodedCoordinates(true, alt);
    for (double dx : new double[] {3, -7}) {
      alt[1].x += dx;
      String next = new Canonizer(m).getEncodedCoordinates(true, alt);
      assertNotEquals(first, next);
      assertEquals(PIN ? first : next, c.getEncodedCoordinates(true, alt));
    }
    assertEquals(first, c.getEncodedCoordinates(true));
  }

  private static String chain(int size, int mask, boolean symmetric) {
    var s = new StringBuilder("Cl");
    for (int i = 0; i < size; i++) s.append((mask & (1 << i)) == 0 ? "[C@H](F)" : "[C@@H](F)");
    return s.append(symmetric ? "Cl" : "Br").toString();
  }

  private static void mirrors(boolean symmetric) {
    for (int n : new int[] {2, 4, 6}) {
      int total = 1 << n;
      var ids = new String[total];
      var ordinary = new String[total];
      var inverted = new boolean[total];
      for (int mask = 0; mask < total; mask++) {
        var m = read(chain(n, mask, symmetric));
        ordinary[mask] = new Canonizer(m).getIDCode();
        var c = new Canonizer(m);
        c.setParities();
        inverted[mask] = c.normalizeEnantiomer();
        assertFalse(c.normalizeEnantiomer());
        ids[mask] = c.getIDCode();
        assertEquals(ordinary[mask], new Canonizer(m).getIDCode());
      }
      int misses = 0;
      for (int mask = 0; mask < total; mask++) {
        int mirror = total - 1 - mask;
        if (!ids[mask].equals(ids[mirror])) misses++;
        if (!PIN || !symmetric) {
          assertEquals(ordinary[inverted[mask] ? mirror : mask], ids[mask]);
          int reverse = Integer.reverse(mask) >>> (32 - n);
          for (int j = 0; j < total; j++) {
            boolean same =
                j == mask
                    || j == mirror
                    || (symmetric && (j == reverse || j == total - 1 - reverse));
            assertEquals(same, ids[mask].equals(ids[j]));
          }
        }
      }
      int classes = symmetric ? (total + 2 * (1 << (n / 2))) / 4 : total / 2;
      assertEquals(PIN && symmetric ? total / 2 : classes, Arrays.stream(ids).distinct().count());
      assertEquals(
          PIN && symmetric
              ? switch (n) {
                case 4 -> 8;
                case 6 -> 48;
                default -> 0;
              }
              : 0,
          misses);
    }
  }

  @Test
  void symmetricMirrors() {
    mirrors(true);
  }

  @Test
  void distinctEnds() {
    mirrors(false);
  }

  @Test
  void relativeParity() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      var m = read("Cl[C@H](F)[C@H](F)Br");
      for (int atom : new int[] {1, 3}) m.setAtomESR(atom, type, 2);
      var c = new Canonizer(m);
      assertFalse(c.normalizeEnantiomer());
      assertEquals(type, c.getTHESRType(1));
      assertEquals(type, c.getTHESRType(3));
      assertEquals(new Canonizer(m).getIDCode(), c.getIDCode());
      assertEquals(2, m.getAtomESRGroup(1));
    }
  }

  @Test
  void tiedGroups() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int n : new int[] {2, 4, 6}) {
        int total = 1 << n;
        var ids = new String[total];
        for (int mask = 0; mask < total; mask++) {
          var m = read(chain(n, mask, true));
          for (int i = 0; i < n; i++) m.setAtomESR(1 + 2 * i, type, 0);
          // No enantiomer normalization here. Only the ordinary group semantics apply.
          ids[mask] = new Canonizer(m).getIDCode();
        }
        int failures = 0;
        for (int mask = 0; mask < total; mask++) {
          int reverse = Integer.reverse(mask) >>> (32 - n);
          assertEquals(ids[mask], ids[total - 1 - reverse]);
          if (!ids[mask].equals(ids[total - 1 - mask])) failures++;
          for (int j = 0; j < total; j++) {
            boolean same =
                j == mask || j == total - 1 - mask || j == reverse || j == total - 1 - reverse;
            if (!same) assertNotEquals(ids[mask], ids[j]);
            else if (!PIN) assertEquals(ids[mask], ids[j]);
          }
        }
        assertEquals(
            PIN
                ? switch (n) {
                  case 4 -> 8;
                  case 6 -> 48;
                  default -> 0;
                }
                : 0,
            failures);
        assertEquals(
            PIN ? total / 2 : (total + 2 * (1 << (n / 2))) / 4,
            Arrays.stream(ids).distinct().count());
      }
  }

  @Test
  void mixedGroups() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int mask = 0; mask < 16; mask++) {
        var m = read(chain(4, mask, false));
        var opposite = read(chain(4, 15 - mask, false));
        for (int a : new int[] {1, 3}) {
          m.setAtomESR(a, type, 1);
          opposite.setAtomESR(a, type, 1);
        }
        var c = new Canonizer(m);
        var other = new Canonizer(opposite);
        String original = new Canonizer(m).getIDCode();
        String reflected = new Canonizer(opposite).getIDCode();
        assertNotEquals(original, reflected);
        c.getGraphIndexes();
        boolean flipped = c.normalizeEnantiomer();
        assertNotEquals(flipped, other.normalizeEnantiomer());
        assertEquals(c.getIDCode(), other.getIDCode());
        assertEquals(flipped ? reflected : original, c.getIDCode());
        assertArrayEquals(
            new Canonizer(flipped ? opposite : m).getGraphIndexes(), c.getGraphIndexes());
        assertEquals(original, new Canonizer(m).getIDCode());
      }
  }
}
