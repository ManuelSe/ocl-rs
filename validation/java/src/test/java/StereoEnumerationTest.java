import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class StereoEnumerationTest {
  private static final boolean PIN = true;
  private static final int AXIS = 7;
  private static final String BIARYL = "c1cc(Br)c(-c2c(I)cccc2F)c(Cl)c1";
  private static final int[] HELPERS = {cHelperParities, cHelperCIP, cHelperSymmetrySimple};

  private static StereoMolecule parse(String s) {
    var m = new SmilesParser().parseMolecule(s);
    assertNotNull(m, s);
    m.ensureHelperArrays(cHelperParities);
    return m;
  }

  private static StereoMolecule biaryl(boolean other, int axisParity, String tail) {
    var m = parse((other ? "F[C@@H](Cl)" : "F[C@H](Cl)") + BIARYL + tail);
    assertTrue(m.isBINAPChiralityBond(AXIS));
    m.setBondParity(AXIS, axisParity, false);
    m.setStereoBondFromBondParity(AXIS);
    m.invalidateHelperArrays(cHelperAll);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(axisParity, m.getBondParity(AXIS));
    return m;
  }

  // Each index must recognize exactly its own product after helper recomputation.
  private static Set<String> products(
      StereoMolecule source,
      boolean skip,
      boolean skipping,
      int size,
      int helpers,
      java.util.function.Function<StereoMolecule, String> signature) {
    var e = new StereoIsomerEnumerator(source, skip);
    assertEquals(skipping, e.isSkippingEnantiomers());
    assertEquals(size, e.getStereoIsomerCount());
    Set<String> states = new HashSet<>(), codes = new HashSet<>();
    String original = source.getIDCode();
    for (int i = size - 1; i >= 0; i--) {
      var p = e.getStereoIsomer(i);
      assertNotSame(source, p);
      p.ensureHelperArrays(helpers);
      assertTrue(states.add(signature.apply(p)));
      assertTrue(codes.add(p.getIDCode()));
      for (int j = 0; j < size; j++) assertEquals(i == j, e.isCorrectStereoIsomer(p, j));
      assertEquals(p.getIDCode(), e.getStereoIsomer(i).getIDCode());
    }
    assertEquals(original, source.getIDCode());
    return states;
  }

  private static String pair(StereoMolecule p) {
    assertEquals(cESRTypeAbs, p.getAtomESRType(1));
    assertEquals(cESRTypeAbs, p.getBondESRType(AXIS));
    return "" + p.getAtomParity(1) + p.getBondParity(AXIS);
  }

  @Test
  void sharedAtomAndAxis() {
    for (int helper : HELPERS)
      for (boolean other : new boolean[] {false, true})
        for (int axis : new int[] {cBondParityEor1, cBondParityZor2})
          for (boolean skip : new boolean[] {false, true}) {
            var m = biaryl(other, axis, "");
            m.setAtomESR(1, cESRTypeAnd, 0);
            m.setBondESR(AXIS, cESRTypeAnd, 0);
            m.ensureHelperArrays(helper);
            assertEquals(cESRTypeAnd, m.getAtomESRType(1));
            assertEquals(cESRTypeAnd, m.getBondESRType(AXIS));
            assertEquals(m.getAtomESRGroup(1), m.getBondESRGroup(AXIS));
            boolean equal = m.getAtomParity(1) == m.getBondParity(AXIS);
            var states =
                products(
                    m,
                    skip,
                    skip,
                    (PIN ? 4 : 2) / (skip ? 2 : 1),
                    helper,
                    StereoEnumerationTest::pair);
            if (PIN) {
              assertEquals(skip ? 2 : 4, states.size());
              assertEquals(
                  2, states.stream().map(s -> s.charAt(0) == s.charAt(1)).distinct().count());
            } else {
              for (String state : states) assertEquals(equal, state.charAt(0) == state.charAt(1));
            }
          }

    // A single group spanning two centres and two axes still has one binary choice.
    for (boolean skip : new boolean[] {false, true}) {
      String part = "F[C@H](Cl)" + BIARYL;
      var m = parse(part + "." + part.replace("@", "@@").replace("(Br)", "(N)"));
      int[] axes =
          java.util.stream.IntStream.range(0, m.getBonds())
              .filter(m::isBINAPChiralityBond)
              .toArray();
      assertEquals(2, axes.length);
      int centre = m.getAtoms() / 2 + 1;
      for (int a : axes) {
        m.setBondParity(a, cBondParityZor2, false);
        m.setStereoBondFromBondParity(a);
      }
      for (int j : new int[] {1, centre}) m.setAtomESR(j, cESRTypeAnd, 0);
      for (int b : axes) m.setBondESR(b, cESRTypeAnd, 0);
      m.ensureHelperArrays(cHelperCIP);
      for (int b : axes) assertEquals(cESRTypeAnd, m.getBondESRType(b));
      var states =
          products(
              m,
              skip,
              skip,
              (PIN ? 4 : 2) / (skip ? 2 : 1),
              cHelperCIP,
              p ->
                  ""
                      + p.getAtomParity(1)
                      + p.getAtomParity(centre)
                      + p.getBondParity(axes[0])
                      + p.getBondParity(axes[1]));
      for (String state : states) {
        assertNotEquals(state.charAt(0), state.charAt(1));
        assertEquals(state.charAt(2), state.charAt(3));
        if (!PIN) assertEquals(state.charAt(0), state.charAt(2));
      }
    }

    // The unknown alkene adds an independent bit after the shared ESR group.
    for (boolean skip : new boolean[] {true, false}) {
      var m = biaryl(false, cBondParityZor2, "C=CF");
      m.setAtomESR(1, cESRTypeAnd, 0);
      m.setBondESR(AXIS, cESRTypeAnd, 0);
      m.ensureHelperArrays(cHelperCIP);
      var states =
          products(
              m,
              skip,
              skip,
              (PIN ? 8 : 4) / (skip ? 2 : 1),
              cHelperCIP,
              p -> {
                int b = p.getBond(p.getAtoms() - 3, p.getAtoms() - 2);
                assertEquals(2, p.getBondOrder(b));
                return pair(p) + p.getBondParity(b);
              });
      assertEquals(
          Set.of('1', '2'),
          states.stream().map(s -> s.charAt(2)).collect(java.util.stream.Collectors.toSet()));
    }
  }

  @Test
  void independentAtomAndAxis() {
    for (boolean skip : new boolean[] {false, true}) {
      for (int atomType : new int[] {cESRTypeAnd, cESRTypeOr}) {
        var m = biaryl(false, cBondParityZor2, "");
        m.setAtomESR(1, atomType, 0);
        m.setBondESR(AXIS, cESRTypeAnd, atomType == cESRTypeAnd ? 1 : 0);
        var states = products(m, skip, skip, skip ? 2 : 4, cHelperCIP, StereoEnumerationTest::pair);
        if (!skip) assertEquals(Set.of("11", "12", "21", "22"), states);
      }
      var unknown = parse("FC(Cl)" + BIARYL);
      products(unknown, skip, skip, skip ? 2 : 4, cHelperCIP, StereoEnumerationTest::pair);
      // Atom and bond namespaces can use the same numeric index.
      unknown.swapAtoms(1, AXIS);
      unknown.ensureHelperArrays(cHelperCIP);
      assertEquals(cAtomParityUnknown, unknown.getAtomParity(AXIS));
      assertEquals(cBondParityUnknown, unknown.getBondParity(AXIS));
      products(
          unknown,
          skip,
          skip,
          skip ? 2 : 4,
          cHelperCIP,
          p -> "" + p.getAtomParity(AXIS) + p.getBondParity(AXIS));
      var fixed = biaryl(false, cBondParityZor2, "");
      fixed.setAtomESR(1, cESRTypeAnd, 0);
      assertEquals(
          Set.of("12", "22"),
          products(fixed, skip, false, 2, cHelperCIP, StereoEnumerationTest::pair));
    }
  }

  private static StereoIsomerEnumerator chain(int n, boolean skip) {
    var m = parse("Cl" + "C(F)".repeat(n) + "Br");
    assertEquals(2 * n + 2, m.getAtoms());
    for (int i = 0; i < n; i++) assertEquals(cAtomParityUnknown, m.getAtomParity(1 + 2 * i));
    return new StereoIsomerEnumerator(m, skip);
  }

  @Test
  void countOverflow() {
    for (boolean skip : new boolean[] {false, true})
      for (int bits : new int[] {31, 32, 33, 63, 64}) {
        var e = chain(bits + (skip ? 1 : 0), skip);
        if (PIN)
          assertEquals(
              switch (bits) {
                case 31, 63 -> Integer.MIN_VALUE;
                case 32, 64 -> 1;
                default -> 2;
              },
              e.getStereoIsomerCount());
        else assertThrows(ArithmeticException.class, e::getStereoIsomerCount);
      }
  }

  @Test
  void countBoundaries() {
    int count = 1;
    for (int i = 0; i <= 30; i++) {
      assertEquals(count, chain(i, false).getStereoIsomerCount());
      assertEquals(count, chain(i + 1, true).getStereoIsomerCount());
      if (i < 30) count *= 2;
    }
  }

  @Test
  void fixedConfiguration() {
    for (int helper : HELPERS)
      for (boolean skip : new boolean[] {false, true}) {
        for (String[] pair :
            new String[][] {
              {"F[C@H](Cl)Br", "F[C@@H](Cl)Br"},
              {"F/C=C/Cl", "F/C=C\\Cl"},
              {"F[C@H](Cl)C(Br)I", "F[C@@H](Cl)C(Br)I"},
              {"F/C=C/C(Cl)Br", "F/C=C\\C(Cl)Br"}
            }) {
          var input = parse(pair[0]);
          var opposite = parse(pair[1]);
          input.ensureHelperArrays(helper);
          opposite.ensureHelperArrays(helper);
          var a = new StereoIsomerEnumerator(input, skip);
          var b = new StereoIsomerEnumerator(opposite, skip);
          assertEquals(a.getStereoIsomerCount(), b.getStereoIsomerCount());
          for (int i = 0; i < a.getStereoIsomerCount(); i++) {
            var right = a.getStereoIsomer(i);
            var wrong = b.getStereoIsomer(i);
            assertNotEquals(right.getIDCode(), wrong.getIDCode());
            assertTrue(a.isCorrectStereoIsomer(right, i));
            assertEquals(PIN, a.isCorrectStereoIsomer(wrong, i));
          }
        }
        var m = biaryl(false, cBondParityEor1, "");
        var e = new StereoIsomerEnumerator(m, skip);
        var other = biaryl(false, cBondParityZor2, "");
        assertNotEquals(m.getIDCode(), other.getIDCode());
        assertEquals(PIN, e.isCorrectStereoIsomer(other, 0));
      }
  }

  @Test
  void varyingConfiguration() {
    for (boolean skip : new boolean[] {false, true}) {
      products(parse("FC=CCl"), skip, false, 2, cHelperCIP, p -> "" + p.getBondParity(1));
      products(
          parse("FC=C=C(Cl)Br"),
          skip,
          skip,
          skip ? 1 : 2,
          cHelperCIP,
          p -> "" + p.getAtomParity(2));
      var states =
          products(
              parse("FC(Cl)C(F)=C(Br)C(Cl)C=CBr"),
              skip,
              skip,
              skip ? 8 : 16,
              cHelperCIP,
              p ->
                  ""
                      + p.getAtomParity(1)
                      + p.getAtomParity(7)
                      + p.getBondParity(4)
                      + p.getBondParity(9));
      for (String s : states) {
        String reflected =
            ""
                + (3 - Character.digit(s.charAt(0), 10))
                + (3 - Character.digit(s.charAt(1), 10))
                + s.substring(2);
        assertEquals(!skip, states.contains(reflected));
      }
    }
  }

  // Enumerate all partial assignments of four distinct fluorinated centres.
  @Test
  void partialAssignments() {
    Set<String> union = new HashSet<>();
    for (int word = 0; word < 81; word++) {
      int code = word;
      StringBuilder input = new StringBuilder("Cl");
      int[] supplied = new int[4];
      int unknown = 0;
      for (int i = 0; i < 4; i++, code /= 3) {
        supplied[i] = code % 3;
        if (supplied[i] == 0) unknown++;
        input.append(
            switch (supplied[i]) {
              case 1 -> "[C@@H](F)";
              case 2 -> "[C@H](F)";
              default -> "C(F)";
            });
      }
      var m = parse(input.append("Br").toString());
      Set<String> expected = new HashSet<>();
      for (int signs = 0; signs < 16; signs++) {
        StringBuilder state = new StringBuilder();
        for (int i = 0; i < 4; i++) {
          int parity = 1 + (signs >> i & 1);
          if (supplied[i] != 0 && parity != supplied[i]) break;
          state.append(parity);
        }
        if (state.length() == 4) expected.add(state.toString());
      }
      for (boolean skip : new boolean[] {false, true}) {
        boolean halves = skip && unknown == 4;
        var states =
            products(
                m,
                skip,
                halves,
                expected.size() / (halves ? 2 : 1),
                cHelperParities,
                p -> {
                  union.add(p.getIDCode());
                  return ""
                      + p.getAtomParity(1)
                      + p.getAtomParity(3)
                      + p.getAtomParity(5)
                      + p.getAtomParity(7);
                });
        if (halves) {
          for (String s : new HashSet<>(states))
            assertTrue(states.add(s.replace('1', '0').replace('2', '1').replace('0', '2')));
        }
        assertEquals(expected, states);
      }
    }
    assertEquals(16, union.size());
  }

  @Test
  void axisOnlyAndRelativeRing() {
    for (boolean skip : new boolean[] {false, true}) {
      var m = parse("F" + BIARYL);
      int b =
          java.util.stream.IntStream.range(0, m.getBonds())
              .filter(m::isBINAPChiralityBond)
              .findFirst()
              .orElseThrow();
      assertEquals(cBondParityUnknown, m.getBondParity(b));
      var states = products(m, skip, skip, skip ? 1 : 2, cHelperCIP, p -> "" + p.getBondParity(b));
      if (!skip) assertEquals(Set.of("1", "2"), states);
      var ring = parse("C[C@H]1CC[C@H](C)CC1");
      assertTrue(ring.isAtomParityPseudo(1));
      assertTrue(ring.isAtomParityPseudo(4));
      assertEquals(
          Set.of(ring.getIDCode()),
          products(ring, skip, false, 1, cHelperCIP, StereoMolecule::getIDCode));
    }
  }
}
