import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;
import org.openmolecules.chem.conf.so.*;

class SelfOrganizationTest {
  private static final boolean PIN = true;

  private static ConformationSelfOrganizer organizer(String smiles) {
    return new ConformationSelfOrganizer(new SmilesParser().parseMolecule(smiles), true);
  }

  private static <T extends ConformationRule> T only(ConformationSelfOrganizer o, Class<T> type) {
    var rules = o.getRuleList().stream().filter(type::isInstance).toList();
    assertEquals(1, rules.size());
    return type.cast(rules.getFirst());
  }

  @Test
  void generation() {
    for (String smiles : List.of("CCCC", "CC#CC", "c1ccccc1", "F[C@](Cl)(Br)I")) {
      var out = organizer(smiles);
      var in = organizer(smiles);
      var c = out.generateOneConformer(123);
      var m = in.generateOneConformerInPlace(123);
      assertSame(in.getMolecule(), m);
      for (int i = 0; i < m.getAllAtoms(); i++)
        assertEquals(0, c.getCoordinates(i).distance(m.getAtomCoordinates(i)), 1e-12);
      var fresh = new SelfOrganizedConformer(m);
      fresh.calculateStrain(in.getRuleList());
      assertEquals(fresh.getTotalStrain(), c.getTotalStrain(), 1e-10);
      double sum = 0;
      for (int i = 0; i < ConformationRule.RULE_NAME.length; i++) sum += c.getRuleStrain(i);
      assertEquals(sum, c.getTotalStrain(), 1e-10);
      assertEquals(Math.pow(10, -sum / 1.36), c.getLikelihood(), 1e-10);
    }
    for (boolean timer : List.of(false, true)) {
      var o = organizer("CCCC");
      var before = new Conformer(o.getMolecule());
      if (timer) o.setStopTime(1);
      else o.setThreadMaster(() -> true);
      assertNull(o.generateOneConformerInPlace(123));
      for (int i = 0; i < 4; i++)
        assertEquals(
            0, before.getCoordinates(i).distance(o.getMolecule().getAtomCoordinates(i)), 0);
    }
    for (boolean keep : List.of(false, true)) {
      var m = new SmilesParser().parseMolecule("CC");
      ConformerGenerator.addHydrogenAtoms(m);
      assertEquals(8, m.getAllAtoms());
      var o = new ConformationSelfOrganizer(m, keep);
      assertSame(m, o.getMolecule());
      assertEquals(keep ? 8 : 2, m.getAllAtoms());
    }
  }

  @Test
  void ruleSelection() {
    var o = organizer("c1ccccc1CC");
    var t = only(o, TorsionRule.class);
    var p = only(o, PlaneRule.class);
    assertTrue(t.isEnabled() && p.isEnabled());
    o.disableTorsionRules();
    assertFalse(t.isEnabled());
    assertTrue(p.isEnabled());
    assertTrue(o.disablePlaneRules());
    assertFalse(p.isEnabled());
    o.enableTorsionRules();
    assertTrue(t.isEnabled());
    assertFalse(p.isEnabled());
    assertTrue(
        o.getRuleList().stream()
            .filter(DistanceRule.class::isInstance)
            .allMatch(ConformationRule::isEnabled));
    assertFalse(organizer("CCCC").disablePlaneRules());
    assertEquals(
        ConformationRule.RULE_TYPE_STEREO,
        only(organizer("F[C@](Cl)(Br)I"), TetrahedralStereoRule.class).getRuleType());
    assertFalse(
        organizer("FC=C=CCl").getRuleList().stream().anyMatch(AxialStereoRule.class::isInstance));
  }

  @Test
  void plane() {
    var o = organizer("c1ccccc1");
    var r = only(o, PlaneRule.class);
    var c = new SelfOrganizedConformer(o.getMolecule());
    // Alternating heights keep the least-squares plane exactly at z = 4.
    for (int i = 0; i < 6; i++)
      c.getCoordinates(i)
          .set(
              2 + Math.cos(i * Math.PI / 3),
              -3 + Math.sin(i * Math.PI / 3),
              4 + (i % 2 == 0 ? .1 : -.1));
    var cog = new Coordinates();
    var n = new Coordinates();
    ConformationRule.calculateNearestPlane(
        c, new int[] {0, 1, 2, 3, 4, 5}, cog, n, new double[6][3]);
    assertEquals(0, cog.distance(new Coordinates(2, -3, 4)), 1e-12);
    assertEquals(1, Math.abs(n.z), 1e-12);
    double[] a = new double[6];
    assertEquals(1.2, r.addStrain(c, a), 1e-12);
    for (double v : a) assertEquals(.2, v, 1e-12);
    assertTrue(r.apply(c, 1));
    for (int i = 0; i < 6; i++) assertEquals(.05, Math.abs(c.getZ(i) - 4), 1e-12);
    assertEquals(.3, r.addStrain(c, null), 1e-12);
  }

  @Test
  void distanceAndLikelihood() {
    var o = organizer("CC");
    var c = new SelfOrganizedConformer(o.getMolecule());
    var d = new DistanceRule(new int[] {0, 1}, new int[] {0, 1}, 1.5, 10);
    assertTrue(d.isFixedDistance());
    var rules = new ArrayList<ConformationRule>(List.of(d));
    assertTrue(Double.isNaN(c.getRuleStrain(0)));
    c.getCoordinates(0).set(0, 0, 0);
    c.getCoordinates(1).set(1.485, 0, 0);
    c.calculateStrain(rules);
    assertEquals(1, c.getTotalStrain(), 1e-12);
    assertEquals(.5, c.getAtomStrain(0), 1e-12);
    assertEquals(.5, c.getAtomStrain(1), 1e-12);
    assertEquals(Math.pow(10, -1 / 1.36), c.getLikelihood(), 1e-12);
    var backup = new SelfOrganizedConformer(c);
    c.setUsed(true);
    assertFalse(backup.isUsed());
    assertTrue(d.apply(c, 1));
    assertEquals(1.5, c.getX(1) - c.getX(0), 1e-12);
    c.invalidateStrain();
    c.calculateStrain(rules);
    assertEquals(0, c.getTotalStrain());
    assertEquals(1, c.getLikelihood());
    assertTrue(backup.isWorseThan(c));
    assertEquals(1, backup.getRuleStrain(ConformationRule.RULE_TYPE_DISTANCE), 1e-12);
    c.copyFrom(backup);
    assertEquals(backup.getLikelihood(), c.getLikelihood());
    assertFalse(c.isUsed());
    for (var range :
        List.of(
            new DistanceRule(new int[] {0, 1}, 1.2, 1.7, 1),
            new DistanceRule(new int[] {0, 1}, new int[] {0, 1}, 1.2, 1.7, 1))) {
      assertFalse(range.isFixedDistance());
      assertEquals(0, range.addStrain(c, null));
      assertFalse(range.apply(c, 1));
    }
    o.printStrainDetails(c);
  }

  // selforganizer-001
  @Test
  void axialHandedness() {
    int[] atoms = {0, 1, 3, 4};
    for (boolean positive : List.of(true, false)) {
      var o = organizer(positive ? "FC=[C@]=CCl" : "FC=[C@@]=CCl");
      var m = o.getMolecule();
      var inferred = only(o, AxialStereoRule.class);
      var direct = new AxialStereoRule(m, atoms, new int[] {2, 2}, false, positive);
      for (var r : List.of(inferred, direct))
        for (int degree : new int[] {-145, -90, -30, 0, 30, 90, 145}) {
          double t = Math.toRadians(degree);
          var c = new SelfOrganizedConformer(m);
          for (int i = 0; i < 5; i++)
            c.getCoordinates(i)
                .set(
                    2 + i,
                    -1 + (i == 0 ? 1 : i == 4 ? Math.cos(t) : 0),
                    5 + (i == 4 ? -Math.sin(t) : 0));
          assertEquals(t, c.calculateTorsion(atoms), 1e-12);
          boolean wrong = positive ? degree < 0 : degree > 0;
          double penalty = (PIN ? degree < 0 : wrong) ? 1 : 0;
          var a = new double[5];
          assertEquals(penalty, r.addStrain(c, a));
          assertArrayEquals(
              new double[] {penalty / 4, penalty / 4, 0, penalty / 4, penalty / 4}, a);
          c.calculateStrain(new ArrayList<>(List.of(r)));
          assertEquals(penalty, c.getRuleStrain(ConformationRule.RULE_TYPE_BINAP));
          assertEquals(wrong, r.apply(c, 1));
          assertEquals(wrong ? -t : t, c.calculateTorsion(atoms), 1e-12);
          assertEquals(PIN && !positive && degree != 0 ? 1 : 0, r.addStrain(c, null));
        }
    }
  }

  // selforganizer-002
  @Test
  void collision() {
    for (boolean seeded : List.of(true, false)) {
      var o = organizer("CCCC");
      var c = seeded ? o.generateOneConformer(123) : new SelfOrganizedConformer(o.getMolecule());
      if (!seeded) {
        c.getCoordinates(0).set(0, 1, 0);
        c.getCoordinates(1).set(0, 0, 0);
        c.getCoordinates(2).set(1, 0, 0);
      }
      c.getCoordinates(3).set(c.getCoordinates(0)).add(.1, .1, .1);
      c.invalidateStrain();
      c.calculateStrain(o.getRuleList());
      var before = new SelfOrganizedConformer(c);
      var t = only(o, TorsionRule.class);
      assertTrue(t.isEnabled());
      if (!seeded && PIN) {
        assertThrows(NullPointerException.class, () -> o.disableCollidingTorsionRules(c));
        assertFalse(t.isEnabled());
        continue;
      }
      assertTrue(o.disableCollidingTorsionRules(c));
      assertFalse(t.isEnabled());
      for (int i = 0; i < 4; i++) {
        double drift = c.getCoordinates(i).distance(before.getCoordinates(i));
        if (i == 1 || i == 2) assertEquals(0, drift);
        else assertTrue(drift > 0 && drift <= .3 * Math.sqrt(3));
      }
      var fresh = new SelfOrganizedConformer(c);
      fresh.invalidateStrain();
      fresh.calculateStrain(o.getRuleList());
      assertNotEquals(before.getTotalStrain(), fresh.getTotalStrain());
      var expected = PIN ? before : fresh;
      assertEquals(expected.getTotalStrain(), c.getTotalStrain());
      assertEquals(expected.getLikelihood(), c.getLikelihood());
      c.calculateStrain(o.getRuleList());
      assertEquals(expected.getTotalStrain(), c.getTotalStrain());
      for (int i = 0; i < 4; i++) assertEquals(expected.getAtomStrain(i), c.getAtomStrain(i));
      for (int i = 0; i < 6; i++) assertEquals(expected.getRuleStrain(i), c.getRuleStrain(i));
    }
  }

  @Test
  void noCollision() {
    var o = organizer("CCCC");
    var c = o.generateOneConformer(123);
    var before = new SelfOrganizedConformer(c);
    assertFalse(o.disableCollidingTorsionRules(c));
    assertTrue(only(o, TorsionRule.class).isEnabled());
    assertEquals(before.getTotalStrain(), c.getTotalStrain());
    for (int i = 0; i < 4; i++)
      assertEquals(0, c.getCoordinates(i).distance(before.getCoordinates(i)));
  }

  // selforganizer-003
  @Test
  void lineRotation() {
    var o = organizer("CC#CC");
    var inferred = only(o, StraightLineRule.class);
    var direct = new StraightLineRule(new int[] {0, 1, 2, 3});
    for (var r : List.of(inferred, direct))
      for (int degree : new int[] {0, 30, 45, 90, 135, 180}) {
        double angle = Math.toRadians(degree);
        var c = new SelfOrganizedConformer(o.getMolecule());
        // Symmetric residuals are orthogonal to both the intercept and the slope.
        for (int i = 0; i < 4; i++) {
          double delta = i == 0 || i == 3 ? .25 : -.25;
          c.getCoordinates(i)
              .set(5 + delta * Math.cos(angle), 3 + delta * Math.sin(angle), i - 1.5);
        }
        double perAtom = (PIN ? 1 + 9 * Math.pow(Math.cos(angle), 2) : 10) / 16;
        double[] a = new double[4];
        assertEquals(4 * perAtom, r.addStrain(c, a), 1e-12);
        for (double v : a) assertEquals(perAtom, v, 1e-12);
        // A further quarter turn around x takes the y displacement into z.
        var turned = new SelfOrganizedConformer(c);
        for (int i = 0; i < 4; i++) turned.getCoordinates(i).set(c.getX(i), -c.getZ(i), c.getY(i));
        assertEquals(4 * perAtom, r.addStrain(turned, null), 1e-12);
        assertTrue(r.apply(c, .5));
        assertEquals(perAtom, r.addStrain(c, null), 1e-12);
        assertTrue(r.apply(c, 1));
        for (int i = 0; i < 4; i++)
          assertEquals(0, c.getCoordinates(i).distance(new Coordinates(5, 3, i - 1.5)), 1e-12);
        assertEquals(0, r.addStrain(c, null), 1e-12);
      }
  }
}
