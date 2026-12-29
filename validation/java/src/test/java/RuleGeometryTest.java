import static org.junit.jupiter.api.Assertions.*;
import static org.openmolecules.chem.conf.so.ConformationRule.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.contrib.HydrogenHandler;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.so.*;

class RuleGeometryTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-10;

  private static StereoMolecule molecule(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperParities);
    return m;
  }

  private static List<TorsionRule> torsions(List<ConformationRule> list) {
    return list.stream()
        .filter(TorsionRule.class::isInstance)
        .map(TorsionRule.class::cast)
        .toList();
  }

  private static List<TorsionRule> generated(StereoMolecule m, boolean reverse) {
    var rules = new ArrayList<ConformationRule>();
    PlaneRule.calculateRules(rules, m);
    if (reverse) Collections.reverse(rules);
    TorsionRule.calculateRules(rules, m);
    return torsions(rules);
  }

  @Test
  void isolatedPlanesAndLinkers() {
    for (String s : List.of("CC(=O)NC", "CC(=O)OC", "CC=CC")) {
      var m = molecule(s);
      assertTrue(generated(m, false).isEmpty());
      var rules = new ArrayList<ConformationRule>();
      PlaneRule.calculateRules(rules, m);
      assertEquals(1, rules.size());
      var r = (PlaneRule) rules.getFirst();
      assertEquals(RULE_TYPE_PLANE, r.getRuleType());
      assertTrue(r.toString().startsWith("plane rule: atoms:"));
    }
    for (String s : List.of("CCCCNC(C)=O", "CC(=O)NCCCC")) {
      var m = molecule(s);
      assertEquals(3, generated(m, false).size());
      HydrogenHandler.addImplicitHydrogens(m);
      assertEquals(5, torsions(new ConformationSelfOrganizer(m, true).getRuleList()).size());
    }
    // A bond between two planes can still rotate.
    var linker = molecule("C/C=C/C=C/C");
    assertEquals(1, generated(linker, false).size());
    assertEquals(1, generated(linker, true).size());
  }

  // selforganizer-007
  @Test
  void planeOrder() {
    // A third plane can cover the torsion even when neither of the first two does.
    var three = molecule("C/C=C/C/C=C/CNC(C)=O");
    var planes = new ArrayList<ConformationRule>();
    PlaneRule.calculateRules(planes, three);
    assertEquals(3, planes.size());
    for (int shift = 0; shift < 3; shift++) {
      var rules = new ArrayList<>(planes);
      Collections.rotate(rules, shift);
      TorsionRule.calculateRules(rules, three);
      assertEquals(PIN && shift != 1 ? 5 : 4, torsions(rules).size());
    }
    for (String group : List.of("N", "O"))
      for (String stereo : List.of("/", "\\")) {
        var first = "C/C=C" + stereo + "C" + group + "C(C)=O";
        var second = "CC(=O)" + group + "C/C=C" + stereo + "C";
        assertEquals(molecule(first).getIDCode(), molecule(second).getIDCode());
        for (boolean alkeneFirst : List.of(false, true)) {
          var m = molecule(alkeneFirst ? first : second);
          for (boolean reversed : List.of(false, true)) {
            var t = generated(m, reversed);
            boolean extra = PIN && (alkeneFirst != reversed);
            assertEquals(extra ? 3 : 2, t.size());
            if (alkeneFirst) {
              // Distinguish the two linker rotors from the already planar amide/ester bond.
              assertTrue(t.stream().anyMatch(r -> r.toString().contains("atoms:1,2,3,4 ")));
              assertTrue(t.stream().anyMatch(r -> r.toString().contains("atoms:5,4,3,2 ")));
              assertEquals(
                  extra, t.stream().anyMatch(r -> r.toString().contains("atoms:3,4,5,7 ")));
            }
          }
          var organizer = new ConformationSelfOrganizer(m, true);
          assertEquals(PIN && alkeneFirst ? 3 : 2, torsions(organizer.getRuleList()).size());
          if (group.equals("N") && alkeneFirst) {
            // The amide torsion is planar at 180 degrees. Measure only its extra contribution.
            var conformer = new Conformer(m);
            conformer.getCoordinates(3).set(-1, 1, 0);
            conformer.getCoordinates(4).set(0, 0, 0);
            conformer.getCoordinates(5).set(1, 0, 0);
            conformer.getCoordinates(7).set(2, -1, 0);
            double extra =
                torsions(organizer.getRuleList()).stream()
                    .filter(r -> r.toString().contains("atoms:3,4,5,7 "))
                    .mapToDouble(r -> r.addStrain(conformer, null))
                    .sum();
            assertEquals(PIN ? 9 : 0, extra, EPS);
          }
          if (group.equals("N")) {
            HydrogenHandler.addImplicitHydrogens(m);
            assertEquals(
                PIN && alkeneFirst ? 5 : 4,
                torsions(new ConformationSelfOrganizer(m, true).getRuleList()).size());
            assertEquals(
                PIN && alkeneFirst ? 3 : 2,
                torsions(new ConformationSelfOrganizer(m, false).getRuleList()).size());
          }
        }
      }
  }

  @Test
  void planeWithPendantGroup() {
    var m = molecule("c1ccccc1CC");
    var plane = new PlaneRule(new int[] {0, 1, 2, 3, 4, 5, 6}, m);
    var rules = new ArrayList<ConformationRule>();
    PlaneRule.calculateRules(rules, m);
    assertEquals(1, rules.size());
    for (ConformationRule r : List.of(plane, rules.getFirst())) {
      var c = new Conformer(m);
      for (int i = 0; i < 6; i++)
        c.getCoordinates(i).set(2 * Math.cos(i * Math.PI / 3), 2 * Math.sin(i * Math.PI / 3), 4);
      // Only the benzylic atom is in the plane rule. Its pendant methyl group moves with it.
      c.getCoordinates(6).set(2, -3, 4);
      c.getCoordinates(7).set(3, -4, 6);
      assertEquals(0, r.addStrain(c, null), EPS);
      c.getCoordinates(6).set(2, -3, 4.4);
      double strain = r.addStrain(c, null);
      assertTrue(strain > 0);
      assertTrue(r.apply(c, 1));
      assertTrue(r.addStrain(c, null) < strain);
      assertEquals(1, c.getX(7) - c.getX(6), EPS);
      assertEquals(-1, c.getY(7) - c.getY(6), EPS);
      assertEquals(1.6, c.getZ(7) - c.getZ(6), EPS);
    }
  }

  @Test
  void lineAndAxisSelection() {
    for (String smiles : List.of("CC#N", "CC#CC#CC", "FC=[C@]=CCl", "FC=[C@@]=CCl", "FC=C=CCl")) {
      var m = molecule(smiles);
      var rules = new ArrayList<ConformationRule>();
      StraightLineRule.calculateRules(rules, m);
      assertEquals(1, rules.size());
      var line = (StraightLineRule) rules.getFirst();
      assertEquals(RULE_TYPE_LINE, line.getRuleType());
      boolean allene = smiles.startsWith("F");
      String strand = allene ? "3,2,1" : smiles.equals("CC#N") ? "2,1,0" : "5,4,3,2,1,0";
      assertEquals("line rule: atoms:" + strand, line.toString());
      TetrahedralStereoRule.calculateRules(rules, m);
      assertEquals(1, rules.size());
      AxialStereoRule.calculateRules(rules, m);
      if (!smiles.contains("@")) assertEquals(1, rules.size());
      else {
        assertEquals(2, rules.size());
        var r = (AxialStereoRule) rules.getLast();
        assertEquals(RULE_TYPE_BINAP, r.getRuleType());
        String sign = smiles.contains("@@") ? "negative" : "positive";
        assertEquals("binap rule (" + sign + " torsion): atoms:0,1,3,4", r.toString());
      }
    }
  }

  private static final int[][] V = {{1, 1, 1}, {0, 0, 0}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};

  @Test
  void tetrahedralInversion() {
    var unspecified = new ArrayList<ConformationRule>();
    TetrahedralStereoRule.calculateRules(unspecified, molecule("FC(Cl)(Br)I"));
    assertTrue(unspecified.isEmpty());
    for (boolean implicit : List.of(false, true))
      for (boolean invert : List.of(false, true)) {
        var m = molecule("F[C" + (invert ? "@@" : "@") + (implicit ? "H](Cl)Br" : "](Cl)(Br)I"));
        var rules = new ArrayList<ConformationRule>();
        TetrahedralStereoRule.calculateRules(rules, m);
        assertEquals(1, rules.size());
        int[] atom = {invert ? 2 : 0, invert ? 0 : 2, 3, implicit ? -1 : 4, 1};
        int[] bond = {invert ? 1 : 0, invert ? 0 : 1, 2, implicit ? -1 : 3};
        var direct = new TetrahedralStereoRule(m, atom, bond);
        var generated = (TetrahedralStereoRule) rules.getFirst();
        assertEquals(direct.toString(), generated.toString());
        for (var r : List.of(direct, generated))
          for (int mirror : new int[] {-1, 1})
            for (int k = 0; k < 3; k++) {
              var c = new Conformer(m);
              for (int i = 0; i < m.getAllAtoms(); i++)
                c.getCoordinates(i)
                    .set(2 + mirror * V[i][k], -4 + V[i][(k + 1) % 3], 7 + V[i][(k + 2) % 3]);
              boolean wrong = invert != (mirror < 0);
              double unit = wrong ? (implicit ? .68 : 1.36) : 0;
              double[] perAtom = new double[m.getAllAtoms()];
              assertEquals(unit * perAtom.length, r.addStrain(c, perAtom), EPS);
              for (double value : perAtom) assertEquals(unit, value, EPS);
              assertEquals(wrong, r.apply(c, 1));
              assertEquals(0, r.addStrain(c, null), EPS);
              assertFalse(r.apply(c, 1));
              var center = c.getCoordinates(1);
              assertEquals(0, center.distance(new Coordinates(2, -4, 7)), EPS);
              var a = c.getCoordinates(0).subC(center);
              var b = c.getCoordinates(2).subC(center);
              var v = c.getCoordinates(3).subC(center);
              double det =
                  a.x * (b.y * v.z - b.z * v.y)
                      + a.y * (b.z * v.x - b.x * v.z)
                      + a.z * (b.x * v.y - b.y * v.x);
              assertEquals(invert ? -4 : 4, det, EPS);
              for (int i = 0; i < m.getAllAtoms(); i++)
                for (int j = 0; j < i; j++)
                  assertEquals(
                      Math.sqrt(i == 1 || j == 1 ? 3 : 8),
                      c.getCoordinates(i).distance(c.getCoordinates(j)),
                      EPS);
            }
      }
  }

  private static SelfOrganizedConformer butane(double degree) {
    var c = new SelfOrganizedConformer(molecule("CCCC"));
    double angle = Math.toRadians(degree);
    for (int i = 0; i < 4; i++)
      c.getCoordinates(i)
          .set(i - 1, i == 0 ? 1 : i == 3 ? Math.cos(angle) : 0, i == 3 ? -Math.sin(angle) : 0);
    return c;
  }

  private static TorsionRule rotor(int side) {
    return new TorsionRule(
        new short[] {0},
        new short[] {100},
        new short[][] {{-20, 20}},
        new int[] {0, 1, 2, 3},
        new int[] {side == 0 ? 0 : 3},
        side);
  }

  @Test
  void periodicTorsion() {
    for (int side : new int[] {0, 1})
      for (int sign : new int[] {-1, 1})
        for (int degree : new int[] {10, 30, 45, 90}) {
          var c = butane(sign * degree);
          var r = rotor(side);
          assertEquals(RULE_TYPE_TORSION, r.getRuleType());
          assertEquals("torsion rule: atoms:0,1,2,3 torsions:0(100)", r.toString());
          double severity = degree == 10 ? 0 : degree == 30 ? .25 : 1;
          double each = 3 * severity * Math.pow(Math.min(60, degree) / 60.0, 2);
          double[] strain = {1, 1, 1, 1};
          assertEquals(2 * each, r.addStrain(c, strain), EPS);
          assertArrayEquals(new double[] {1 + each, 1, 1, 1 + each}, strain, EPS);
          var saved = new Conformer(c);
          assertEquals(degree != 10, r.apply(c, .5));
          int fixed = side == 0 ? 3 : 0;
          assertEquals(0, c.getCoordinates(fixed).distance(saved.getCoordinates(fixed)), EPS);
          assertEquals(Math.sqrt(2), c.getCoordinates(0).distance(c.getCoordinates(1)), EPS);
          assertEquals(Math.sqrt(2), c.getCoordinates(2).distance(c.getCoordinates(3)), EPS);
          double expected = Math.toRadians(degree * (1 - .5 * severity));
          assertEquals(Math.cos(expected), c.getY(0) * c.getY(3) + c.getZ(0) * c.getZ(3), EPS);
          assertEquals(
              -sign * Math.sin(expected), c.getY(0) * c.getZ(3) - c.getZ(0) * c.getY(3), EPS);
        }
  }

  // Isolate the threshold from the force field by supplying a single known atom contribution.
  private static class Load extends ConformationRule {
    Load(int atom) {
      super(new int[] {atom});
    }

    public int getRuleType() {
      return RULE_TYPE_DISTANCE;
    }

    public double addStrain(Conformer c, double[] a) {
      if (a != null) a[mAtom[0]] += .1;
      return .1;
    }

    public boolean apply(Conformer c, double f) {
      return false;
    }

    public String toString() {
      return "test load";
    }
  }

  @Test
  void collisionSelection() {
    for (int i = 0; i < 4; i++) {
      var c = butane(0);
      var r = rotor(0);
      ConformationRule load = new Load(i);
      assertEquals(RULE_TYPE_DISTANCE, load.getRuleType());
      assertFalse(load.apply(c, 1));
      assertEquals(.1, load.addStrain(c, null));
      // The no-argument distance rule is a placeholder and must never be scored.
      var placeholder = new DistanceRule();
      placeholder.setEnabled(false);
      c.calculateStrain(new ArrayList<>(List.of(placeholder, load, r)));
      assertEquals(.1, c.getTotalStrain(), EPS);
      boolean terminal = i == 0 || i == 3;
      assertEquals(terminal, r.disableIfColliding(c));
      assertEquals(!terminal, r.isEnabled());
    }
  }
}
