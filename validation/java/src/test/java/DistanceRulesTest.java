import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.so.*;

class DistanceRulesTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static DistanceRule pair(StereoMolecule m, int a, int b) {
    var rules = new ArrayList<ConformationRule>();
    DistanceRule.calculateRules(rules, m);
    String prefix = "distance rule: atoms:" + Math.max(a, b) + "," + Math.min(a, b) + " ";
    var found = rules.stream().filter(r -> r.toString().startsWith(prefix)).toList();
    assertEquals(1, found.size(), prefix);
    return assertInstanceOf(DistanceRule.class, found.getFirst());
  }

  private static void terminal(String text, boolean fixed, double lower, double upper) {
    var m = mol(text);
    int last = m.getAllAtoms() - 1;
    var r = pair(m, last, 0);
    assertEquals(fixed, r.isFixedDistance());
    assertEquals(ConformationRule.RULE_TYPE_DISTANCE, r.getRuleType());
    for (double distance : new double[] {1, 9})
      for (double fraction : new double[] {.25, 1}) {
        var c = new Conformer(m);
        c.getCoordinates(0).set(2, 5, -3);
        c.getCoordinates(last).set(2 + .6 * distance, 5, -3 + .8 * distance);
        var before = new Conformer(c);
        double target = distance == 1 ? lower : upper;
        assertTrue(r.apply(c, fraction));
        assertEquals(
            distance + fraction * (target - distance),
            c.getCoordinates(last).distance(c.getCoordinates(0)),
            1e-12,
            text);
        for (int i = 1; i < last; i++)
          assertEquals(0, c.getCoordinates(i).distance(before.getCoordinates(i)), 0);
        if (fraction == 1) assertFalse(r.apply(c, 1));
      }
  }

  @Test
  void fixedGeometry() {
    // Direct table values in Å. Float arithmetic is part of the model's angle conversion.
    terminal("CC", true, 1.5229f, 1.5229f);
    double tetra = 109.47f * (float) Math.PI / 180f;
    double chord = 2 * 1.5076f * Math.sin(tetra / 2);
    terminal("CCC", true, chord, chord);
    double span = (1.1979f + 2.0 * 1.4493f);
    terminal("CC#CC", true, span, span);
    double trigonal = 120f * (float) Math.PI / 180f;
    double axial = 1.3291f - 2 * 1.4936f * Math.cos(trigonal);
    double ortho = 1.4936f * Math.sin(trigonal);
    double trans = Math.hypot(axial, 2 * ortho);
    terminal("C/C=C/C", true, trans, trans);
    terminal("C/C=C\\C", true, axial, axial);
    terminal("CC=CC", false, axial, trans);
    double allene = Math.hypot(axial - 1.3291f + 2 * 1.3021f, Math.sqrt(2) * ortho);
    terminal("CC=C=CC", true, allene, allene);
  }

  @Test
  void distanceBounds() {
    double tetra = 109.47f * (float) Math.PI / 180f;
    double axial = 1.5199f - 2 * 1.5076f * Math.cos(tetra);
    double radius = 1.5076f * Math.sin(tetra);
    double anti = Math.hypot(axial, 2 * radius);
    // The sampled gauche vector uses (0.5, 0.866), without renormalization.
    double gauche = Math.hypot(axial, radius * Math.hypot(.5, .866));
    terminal("CCCC", false, gauche, anti);
    var c = mol("CCCCC");
    var r = pair(c, 4, 0);
    assertFalse(r.isFixedDistance());
    double firstTwo = Math.hypot(1.5076f - 1.5199f * Math.cos(tetra), 1.5199f * Math.sin(tetra));
    terminal("CCCCC", false, 2 * 1.77f, firstTwo + 1.5199f + 1.5076f);
    var range = new DistanceRule(new int[] {0, 1}, 1, 2, 1);
    var disconnected = new Conformer(mol("C.O"));
    disconnected.getCoordinates(0).set(0, 0, 0);
    disconnected.getCoordinates(1).set(2.5, 0, 0);
    assertEquals(160, range.addStrain(disconnected, null), 1e-12);
    range.printStrain(disconnected);
    assertTrue(range.apply(disconnected, 1));
    assertEquals(.25, disconnected.getX(0));
    assertEquals(2.25, disconnected.getX(1));
    assertFalse(range.apply(disconnected, 1));
  }

  @Test
  void branchMovement() {
    var m = mol("CCCC");
    for (int end : new int[] {0, 3}) {
      int root = end == 0 ? 1 : 2;
      var c = new Conformer(m);
      c.getCoordinates(root).set(0, 0, 0);
      c.getCoordinates(end).set(0, 0, 2);
      var before = new Conformer(c);
      assertTrue(pair(m, end, root).apply(c, 1));
      for (int i = 0; i < 4; i++)
        if (i != end) assertEquals(0, c.getCoordinates(i).distance(before.getCoordinates(i)), 0);
      assertEquals(1.5076f, c.getZ(end), 1e-12);
    }
    var c = new Conformer(m);
    for (int i = 0; i < 4; i++) c.getCoordinates(i).set(i * 2, 2, 3);
    assertTrue(pair(m, 1, 2).apply(c, 1));
    assertEquals(1.5199f, c.getX(2) - c.getX(1), 1e-12);
    assertEquals(2, c.getX(1) - c.getX(0), 1e-12);
    assertEquals(2, c.getX(3) - c.getX(2), 1e-12);
  }

  @Test
  void combinedScores() {
    var m = mol("CCC");
    var c = new SelfOrganizedConformer(m);
    for (int i = 0; i < 3; i++) c.getCoordinates(i).set(i * .99, 0, 0);
    var left = new DistanceRule(new int[] {0, 1}, new int[] {0, 1}, 1, 10);
    var right = new DistanceRule(new int[] {1, 2}, new int[] {1, 2}, 1, 10);
    var span = new DistanceRule(new int[] {0, 2}, new int[] {1}, 2, 5);
    var rules = new ArrayList<ConformationRule>(List.of(left, right, span));
    c.setBondTorsion(1, (short) -90);
    c.calculateStrain(rules);
    assertEquals(2.8, c.getRuleStrain(ConformationRule.RULE_TYPE_DISTANCE), 1e-12);
    for (int i = 1; i < 6; i++) assertEquals(0, c.getRuleStrain(i));
    for (int i = 0; i < 3; i++) assertEquals(i == 1 ? 1 : .9, c.getAtomStrain(i), 1e-12);
    assertEquals(Math.pow(10, -2.8 / 1.36), c.getLikelihood(), 1e-14);
    c.setUsed(true);
    var copy = new SelfOrganizedConformer(m);
    copy.copyFrom(c);
    c.setBondTorsion(1, (short) 100);
    span.setEnabled(false);
    c.invalidateStrain();
    c.calculateStrain(rules);
    assertEquals(2, c.getTotalStrain(), 1e-12);
    assertEquals(Math.pow(10, -2 / 1.36), c.getLikelihood(), 1e-14);
    assertTrue(copy.isWorseThan(c));
    assertTrue(copy.isUsed());
    assertEquals(270, copy.getBondTorsion(1));
    assertEquals(2.8, copy.getRuleStrain(0), 1e-12);
    assertEquals(Math.pow(10, -2.8 / 1.36), copy.getLikelihood(), 1e-14);
    left.setEnabled(false);
    right.setEnabled(false);
    c.invalidateStrain();
    c.calculateStrain(rules);
    assertEquals(0, c.getTotalStrain());
    assertEquals(1, c.getLikelihood());
  }

  // selforganizer-004
  @Test
  void contactSymmetry() {
    for (String text : List.of("C.O", "O.C", "C.C", "O.O", "Cl.F", "F.Cl")) {
      var m = mol(text);
      var r = pair(m, 0, 1);
      double a = radius(m.getAtomicNo(0)), b = radius(m.getAtomicNo(1));
      var c = new SelfOrganizedConformer(m);
      for (double distance : new double[] {2.9, 3, 1.015 * (a + b), 1.03 * (a + b)}) {
        c.getCoordinates(0).set(0, 0, 0);
        c.getCoordinates(1).set(0, 0, distance);
        double effective = PIN ? 1.02 * a + b : 1.02 * (a + b);
        double repulsive = Math.pow(effective / distance, 6);
        double score = Math.max(0, 2 * repulsive * (repulsive - 1));
        double[] atom = new double[2];
        assertEquals(score, r.addStrain(c, atom), 1e-12);
        assertEquals(score / 2, atom[0], 1e-12);
        assertEquals(score / 2, atom[1], 1e-12);
        c.invalidateStrain();
        c.calculateStrain(new ArrayList<>(List.of(r)));
        assertEquals(score, c.getTotalStrain(), 1e-12);
        assertEquals(score, c.getRuleStrain(0), 1e-12);
        assertEquals(Math.pow(10, -score / 1.36), c.getLikelihood(), 1e-12);
      }
    }
  }

  private static double radius(int z) {
    return switch (z) {
      case 6 -> 1.77f;
      case 8 -> 1.50f;
      case 9 -> 1.46f;
      case 17 -> 1.82f;
      default -> throw new AssertionError();
    };
  }

  // selforganizer-005
  @Test
  void pathExclusions() {
    // Hexane path 0–1–2–3–5–4. The first neighbour visited from 5 need not be on the path to 0.
    for (int first : new int[] {3, 4})
      for (double fraction : new double[] {.5, 1})
        for (double initial : new double[] {2, 8}) {
          var m = new StereoMolecule();
          for (int i = 0; i < 6; i++) m.addAtom(6);
          for (int i = 0; i < 3; i++) m.addBond(i, i + 1, 1);
          m.addBond(5, first, 1);
          m.addBond(5, 7 - first, 1);
          m.ensureHelperArrays(Molecule.cHelperCIP);
          var r = pair(m, 0, 5);
          boolean wrong = PIN && first == 4;
          assertTrue(r.toString().endsWith(wrong ? "not:4,1" : "not:3,1"));
          var c = new Conformer(m);
          for (int i = 0; i < 6; i++) c.getCoordinates(i).set(i, 2 * i, 3);
          c.getCoordinates(5).set(initial, 0, 3);
          var before = new Conformer(c);
          double tetra = 109.47f * (float) Math.PI / 180f;
          double maximum = 2 * 1.5199f * Math.sin(tetra / 2) + 1.5199f + 1.5076f;
          double delta = ((initial == 2 ? 2 * 1.77f : maximum) - initial) * fraction / 2;
          assertTrue(r.apply(c, fraction));
          for (int i = 0; i < 6; i++) {
            double shift =
                wrong
                    ? (i == 0 || i == 4 ? 0 : delta)
                    : i == 0 ? -delta : i == 4 || i == 5 ? delta : 0;
            assertEquals(shift, c.getX(i) - before.getX(i), 1e-12);
            assertEquals(before.getY(i), c.getY(i));
            assertEquals(before.getZ(i), c.getZ(i));
          }
          assertEquals(
              initial + (wrong ? delta : 2 * delta),
              c.getCoordinates(0).distance(c.getCoordinates(5)),
              1e-12);
        }
  }

  // selforganizer-006
  @Test
  void coincidence() {
    for (String text : List.of("CC", "C.C"))
      for (double initial : new double[] {0, Double.MIN_VALUE, 1e-80, 1e-30}) {
        boolean fixed = text.equals("CC");
        var m = mol(text);
        var r = pair(m, 0, 1);
        var c = new SelfOrganizedConformer(m);
        c.getCoordinates(0).set(0, 0, 0);
        c.getCoordinates(1).set(initial, 0, 0);
        c.calculateStrain(new ArrayList<>(List.of(r)));
        boolean lost = PIN && !fixed && initial < 1e-30;
        double expected = fixed ? 10000 : lost ? 0 : Double.POSITIVE_INFINITY;
        assertEquals(expected, c.getTotalStrain());
        assertEquals(lost ? Double.NaN : expected, c.getRuleStrain(0));
        for (int i = 0; i < 2; i++) assertEquals(expected / 2, c.getAtomStrain(i));
        assertEquals(lost ? 1 : 0, c.getLikelihood());
        boolean zero = initial <= Double.MIN_VALUE;
        assertEquals(PIN || !zero, r.apply(c, 1));
        if (PIN && zero) {
          for (int i = 0; i < 2; i++) {
            assertFalse(Double.isFinite(c.getX(i)));
            assertTrue(Double.isNaN(c.getY(i)));
            assertTrue(Double.isNaN(c.getZ(i)));
          }
        } else if (zero) {
          assertEquals(0, c.getX(0));
          assertEquals(initial, c.getX(1));
          for (int i = 0; i < 2; i++) {
            assertEquals(0, c.getY(i));
            assertEquals(0, c.getZ(i));
          }
        } else assertEquals(fixed ? 1.5229f : 2 * 1.77f, c.getX(1) - c.getX(0), 1e-12);
      }
  }
}
