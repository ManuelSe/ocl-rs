import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.docking.scoring.chemscore.*;
import com.actelion.research.chem.docking.scoring.idoscore.InteractionTerm;
import com.actelion.research.chem.docking.scoring.plp.REPTerm;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import com.actelion.research.chem.potentialenergy.PotentialEnergyTerm;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class InteractionAuditTest {
  private record Pose(Conformer ligand, PotentialEnergyTerm term) {
    double value() {
      return term.getFGValue(new double[3 * ligand.getSize()]);
    }

    double[] gradient() {
      double[] g = new double[3 * ligand.getSize()];
      double e = term.getFGValue(g);
      assertEquals(value(), e);
      double[] shifted = new double[g.length];
      Arrays.fill(shifted, 2);
      assertEquals(e, term.getFGValue(shifted));
      for (int i = 0; i < g.length; i++) assertEquals(2 + g[i], shifted[i], 1e-12);
      return g;
    }

    double[] difference(double h) {
      double[] result = new double[3 * ligand.getSize()];
      for (int i = 0; i < result.length; i++) {
        Coordinates c = ligand.getCoordinates(i / 3);
        var original = new Coordinates(c);
        var step = new Coordinates(i % 3 == 0 ? h : 0, i % 3 == 1 ? h : 0, i % 3 == 2 ? h : 0);
        c.set(original.addC(step));
        double plus = value();
        c.set(original.subC(step));
        double minus = value();
        c.set(original);
        result[i] = (plus - minus) / (2 * h);
      }
      return result;
    }

    void check(double factor) {
      double[] expected = difference(1e-5);
      assertArrayEquals(expected, difference(1e-6), 1e-7);
      for (int i = 0; i < expected.length; i++) expected[i] *= factor;
      assertArrayEquals(expected, gradient(), 1e-7);
    }
  }

  private static Conformer explicit(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(0, m.getImplicitHydrogens());
    return new Conformer(m);
  }

  private static Conformer acceptor(double r, double degrees, boolean ether) {
    var a = explicit(ether ? "O(C)C" : "O=C");
    a.getCoordinates(0).set(r, 0, 0);
    double t = Math.toRadians(degrees);
    double bond = ether ? 1.43 : 1.21;
    a.getCoordinates(1).set(r - bond * Math.cos(t), bond * Math.sin(t), 0);
    if (ether) a.getCoordinates(2).set(r - bond * Math.cos(t), -bond * Math.sin(t), 0);
    return a;
  }

  private static int[] neighbours(Conformer a) {
    var m = a.getMolecule();
    int[] result = new int[m.getConnAtoms(0)];
    for (int i = 0; i < result.length; i++) result[i] = m.getConnAtom(0, i);
    return result;
  }

  private static Pose hydrogen(double r, boolean ligandDonates, double scale) {
    var a = acceptor(r, 120, false);
    var donor = explicit("N");
    donor.getCoordinates(0).set(-1, 0, 0);
    donor.getCoordinates(1).set(0, 0, 0);
    var lig = ligandDonates ? donor : a;
    var rec = ligandDonates ? a : donor;
    return new Pose(lig, HBTerm.create(rec, lig, 0, 0, 1, !ligandDonates, ligandDonates,
        neighbours(a), scale));
  }

  private static Pose metal(boolean simple, double r, double angle, boolean ether) {
    var a = acceptor(r, angle, ether);
    var metal = explicit(simple ? "[Mg+2]" : "[Zn+2]");
    metal.getCoordinates(0).set(0, 0, 0);
    return new Pose(a, simple
        ? SimpleMetalTerm.create(metal, a, 0, 0, neighbours(a), 1)
        : MetalTerm.create(a, 0, metal, 0, neighbours(a), new Coordinates(2.2, 0, 0), 1));
  }

  @Test
  void dockingFeaturePreconditions() {
    for (String smiles : List.of("N", "O=C", "O(C)C", "[Mg+2]", "[Zn+2]")) {
      var m = explicit(smiles).getMolecule();
      Set<Integer> acceptors = new TreeSet<>(), hydrogens = new TreeSet<>(),
          donors = new TreeSet<>(), metals = new TreeSet<>();
      ChemPLP.identifyHBondFunctionality(m, acceptors, hydrogens, donors, metals,
          new HashMap<>(), new HashMap<>());
      if (smiles.equals("N")) {
        assertEquals(Set.of(0), donors);
        assertEquals(Set.of(1, 2, 3), hydrogens);
      } else if (smiles.startsWith("O")) {
        assertEquals(Set.of(0), acceptors);
      } else {
        assertEquals(Set.of(0), metals);
      }
    }
  }

  @Test
  void radialScoreControls() {
    for (boolean donor : new boolean[] {true, false}) {
      for (double r : new double[] {1.1, 1.2, 1.4, 1.6, 1.85, 2.1, 2.3, 2.5, 2.6}) {
        double expected = -3 * Math.clamp((0.65 - Math.abs(r - 1.85)) / 0.4, 0, 1);
        var hb = hydrogen(r, donor, 1);
        assertEquals(expected, hb.value(), 1e-12);
        if (r == 1.4 || r == 2.3) {
          double slope = (donor ? -1 : 1) * (r < 1.85 ? -7.5 : 7.5);
          for (double h : new double[] {1e-5, 1e-6})
            assertEquals(slope, hb.difference(h)[donor ? 3 : 0], 1e-7);
        } else if (r == 1.85 || r > 2.5) hb.check(1);
      }
    }
    for (boolean simple : new boolean[] {true, false}) {
      double r = simple ? 2.8 : 2.9;
      var pose = metal(simple, r, 120, false);
      assertEquals(-3, pose.value(), 1e-12);
      pose.check(1);
      assertEquals(simple ? 15 : 30, pose.gradient()[0], 1e-12);
      assertEquals(simple ? -0.0 : 0.0, metal(simple, 3.1, 120, false).value());
      assertEquals(-6, metal(simple, 2.2, 120, false).value());
    }
  }

  @Test
  void repeatedScoreWeight() {
    // interaction-001. The extra factors characterize the defect on the pin.
    for (boolean donor : new boolean[] {true, false}) {
      for (double scale : new double[] {1, 1.5}) {
        for (double r : new double[] {1.4, 2.3}) {
          var hb = hydrogen(r, donor, scale);
          assertEquals(-1.5 * scale, hb.value(), 1e-12);
          hb.check(-3 * scale * scale);
        }
      }
    }
    // Bend D-H-A to 130 degrees, keeping H...O at 2.3 A.
    var bent = hydrogen(2.3, true, 1);
    double theta = Math.toRadians(130);
    bent.ligand.getCoordinates(0).set(Math.cos(theta), Math.sin(theta), 0);
    assertEquals(-0.9, bent.value(), 1e-12);
    bent.check(-3);
    for (boolean simple : new boolean[] {true, false}) {
      var pose = metal(simple, simple ? 2.8 : 2.9, 125, true);
      assertEquals(-3, pose.value(), 1e-12);
      pose.check(-6);
    }
  }

  @Test
  void angularScoreControls() {
    for (boolean simple : new boolean[] {true, false}) {
      for (int angle : new int[] {85, 90, 95, 100, 120}) {
        var p = metal(simple, 2.2, angle, false);
        assertEquals(-6 * Math.clamp((angle - 90) / 10.0, 0, 1), p.value(), 1e-12);
        if (angle == 95) {
          double slope = -6 * 18 / Math.PI * Math.sin(Math.toRadians(angle)) / 1.21;
          for (double h : new double[] {1e-5, 1e-6})
            assertEquals(slope, p.difference(h)[3], 1e-7);
        } else if (angle != 90 && angle != 100) p.check(1);
      }
    }
  }

  @Test
  void metalAngleBypassesProduct() {
    // interaction-002. One neighbour isolates the angle buffer from repeated weights.
    for (boolean simple : new boolean[] {true, false}) {
      var p = metal(simple, 2.2, 95, false);
      assertEquals(-3, p.value(), 1e-12);
      p.check(-1.0 / 6);
    }
  }

  @Test
  void mixedMetalDerivatives() {
    // Both factors vary. A second neighbour exposes repeated score weighting.
    for (boolean simple : new boolean[] {true, false}) {
      double r = simple ? 2.8 : 2.9;
      var p = metal(simple, r, 95, true);
      double angle = Math.toRadians(155);
      p.ligand.getCoordinates(2).set(r - 1.43 * Math.cos(angle), -1.43 * Math.sin(angle), 0);
      assertEquals(-1.5, p.value(), 1e-12);
      double carbon = -3 * 18 / Math.PI * Math.sin(Math.toRadians(95)) / 1.43;
      assertEquals(carbon, p.difference(1e-5)[3], 1e-7);
      assertEquals(carbon, p.difference(1e-6)[3], 1e-7);
      assertEquals(-carbon / 3, p.gradient()[3], 1e-7);
    }
  }

  @Test
  void repulsiveAndKnowledgeBasedPairs() {
    var receptor = explicit("C");
    var ligand = explicit("C");
    receptor.getCoordinates(0).set(0, 0, 0);
    int[] types = {InteractionAtomTypeCalculator.getAtomType(receptor.getMolecule(), 0)};
    var rep = new Pose(ligand, REPTerm.create(receptor, ligand, 0, 0));
    var stat = new Pose(ligand, InteractionTerm.create(receptor, ligand, 0, 0, types, types));
    assertNotNull(stat.term);
    for (double r : new double[] {1.6, 3.2, 3.75, 4.35, 5, 5.81}) {
      ligand.getCoordinates(0).set(r, 0, 0);
      double expected = r < 3.2 ? 20 + (0.05 - 20) * r / 3.2 : 0.05 * Math.max(0, 5-r) / 1.8;
      assertEquals(expected, rep.value(), 1e-12);
      if (r != 3.2 && r != 5) rep.check(1);
      stat.check(1);
      if (r == 5.81) assertEquals(0, stat.value());
      double score = stat.value();
      if (r == 3.75) assertNotEquals(0, score);
      receptor.getCoordinates(0).set(1, 2, 3);
      ligand.getCoordinates(0).set(1, 2+r, 3);
      assertEquals(score, stat.value(), 1e-12);
      receptor.getCoordinates(0).set(0, 0, 0);
    }
  }
}
