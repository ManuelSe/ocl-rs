import static com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.scoring.ProbeScanning;
import com.actelion.research.chem.docking.scoring.ProbeScanning.Probe;
import com.actelion.research.chem.docking.scoring.chemscore.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import com.actelion.research.chem.potentialenergy.AngleConstraint;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ProbeScoreAuditTest {
  private static final boolean PIN = true;

  private static StereoMolecule explicit(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test void roundedProjection() throws Exception {
    for (int sign : new int[]{-1, 1}) {
      var a = new Coordinates(0, .15, 1.2);
      var b = new Coordinates(0, sign * .35, sign * 2.8);
      double expected = sign * (PIN ? Math.nextUp(1.0) : 1.0);
      var u = new Coordinates(a).unit();
      var v = new Coordinates(b).unit();
      assertEquals(expected, u.cosAngle(v));
      assertEquals(expected, v.cosAngle(u));

      var c = new Conformer(explicit("CCC"));
      c.getCoordinates(0).set(a);
      c.getCoordinates(1).set(0, 0, 0);
      c.getCoordinates(2).set(b);
      var constraint = new AngleConstraint(c, new int[]{0,1,2}, sign == 1 ? 0 : 180);
      double[] g = new double[3*c.getSize()];
      assertEquals(PIN ? Double.NaN : 0, constraint.getFGValue(g));
      if (!PIN) assertArrayEquals(new double[g.length], g, 0);

      // At the carbonyl O the opposite direction gives full hydrogen bonding.
      var m = explicit("O=C");
      m.getAtomCoordinates(0).set(0,0,0);
      m.getAtomCoordinates(1).set(a);
      var carbonyl = new Conformer(m);
      var metal = new Conformer(explicit("[Zn+2]"));
      metal.getCoordinates(0).set(0, sign * .26, sign * 2.08);
      var simple = SimpleMetalTerm.create(metal, carbonyl, 0, 0, new int[]{1}, 1);
      var fit = MetalTerm.create(carbonyl, 0, metal, 0, new int[]{1}, new Coordinates(4,0,0), 1);
      double[] mg = new double[3*carbonyl.getSize()];
      assertEquals(0, fit.getFGValue(mg), 0);
      var point = new Coordinates();
      fit.setFitPoint(point);
      assertEquals(0, fit.getFitPoint().dist());
      double metalScore = PIN ? Double.NaN : sign == 1 ? 0 : -6;
      assertEquals(metalScore, fit.getFGValue(mg), 0);
      assertEquals(metalScore, simple.getFGValue(mg), 0);

      var ammonia = new Conformer(explicit("N"));
      ammonia.getCoordinates(0).set(0, sign * .335, sign * 2.68);
      ammonia.getCoordinates(1).set(0, sign * .21, sign * 1.68);
      var hb = HBTerm.create(carbonyl, ammonia, 0, 0, 1, false, true, new int[]{1}, 1);
      double[] hg = new double[3*ammonia.getSize()];
      assertEquals(PIN ? Double.NaN : sign == 1 ? 0 : -3, hb.getFGValue(hg), 0);
      if (!PIN) {
        assertArrayEquals(new double[mg.length], mg, 0);
        assertArrayEquals(new double[hg.length], hg, 0);
      }
      for (int level : new int[]{Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
        m.ensureHelperArrays(level);
        var scan = new ProbeScanning(m, Set.of(0), new MoleculeGrid(m));
        var probe = new Probe(b, DONOR);
        scan.init(probe);
        assertEquals(PIN ? Double.NaN : sign == 1 ? -1 : -4, scan.getScore());
        probe.updateCoordinates(new Coordinates(0,0,-2.85));
        assertEquals(-4, scan.getScore());
      }
    }
  }

  @Test void projectionControls() {
    var x = new Coordinates(1,0,0);
    assertEquals(0, x.cosAngle(new Coordinates()));
    assertEquals(0, new Coordinates(1e-200,0,0).cosAngle(x));
    assertTrue(Double.isNaN(new Coordinates(Double.NaN,0,0).cosAngle(x)));
    assertTrue(Double.isNaN(new Coordinates(Double.POSITIVE_INFINITY,0,0).cosAngle(x)));
    assertEquals(-0.0, new Coordinates(-1,-0.,-0.).cosAngle(new Coordinates(0,1,1)));
    for (double r : new double[]{1e-150, 1e-70, 1, 1e70, 1e150})
      for (int i = 0; i <= 180; i++) {
        double theta = Math.toRadians(i);
        var v = new Coordinates(r*Math.cos(theta), r*Math.sin(theta), 0);
        assertEquals(Math.cos(theta), x.cosAngle(v), 5e-16);
      }
  }

  // Linear interpolation between successive (distance, score) knots.
  private static double profile(double d, double... p) {
    for (int i = 2; i < p.length; i += 2)
      if (d <= p[i]) {
        double f = (d - p[i-2]) / (p[i] - p[i-2]);
        return p[i-1] * (1-f) + p[i+1] * f;
      }
    return 0;
  }

  private static double hbond(double d) {
    return profile(d, 0,20, 2.3,0, 2.6,-1, 3.1,-1, 3.4,0);
  }

  private static double radial(double d) {
    return profile(d, 0,0, 1.2,0, 1.6,1, 2.1,1, 2.5,0);
  }

  @Test void receptorDonates() throws Exception {
    for (boolean charged : new boolean[]{true,false}) {
      var m = explicit(charged ? "[NH4+]" : "N");
      m.getAtomCoordinates(0).set(-1,0,0);
      m.getAtomCoordinates(1).set(0,0,0);
      var scan = new ProbeScanning(m, Set.of(0,1), null);
      for (var type : List.of(ACCEPTOR, NEG_CHARGE)) {
        var probe = new Probe(new Coordinates(), type);
        scan.init(probe);
        double weight = charged && type == NEG_CHARGE ? -6 : -3;
        for (int step = 10; step <= 27; step++) {
          double d = step / 10.;
          for (int degrees = 0; degrees <= 120; degrees += 5) {
            double a = Math.toRadians(degrees);
            probe.updateCoordinates(new Coordinates(d*Math.cos(a),d*Math.sin(a),0));
            double distance = Math.sqrt(1 + d*d + 2*d*Math.cos(a));
            double angle = Math.clamp((80-degrees)/50., 0, 1);
            double want = hbond(distance) + weight * radial(d) * angle;
            assertEquals(want, scan.getScore(), 3e-13);
            assertEquals(want, scan.getScore(), 3e-13);
          }
        }
      }
    }
  }

  @Test void probeDonates() throws Exception {
    for (String smiles : List.of("O=C", "O(C)C", "[O-]C=O")) {
      var m = explicit(smiles);
      m.getAtomCoordinates(0).set(0,0,0);
      m.getAtomCoordinates(1).set(-1,0,0);
      boolean two = smiles.equals("O(C)C");
      if (two) m.getAtomCoordinates(2).set(0,-1,0);
      var scan = new ProbeScanning(m, Set.of(0), null);
      for (var type : List.of(DONOR, POS_CHARGE)) {
        var probe = new Probe(new Coordinates(), type);
        scan.init(probe);
        double weight = smiles.startsWith("[O-]") && type == POS_CHARGE ? -6 : -3;
        for (int step = 20; step <= 36; step++) {
          double d = step / 10.;
          for (int degrees = 0; degrees <= 120; degrees += 5) {
            double a = Math.toRadians(degrees);
            probe.updateCoordinates(new Coordinates(d*Math.cos(a),d*Math.sin(a),0));
            double angular = Math.clamp((100-degrees)/20., 0, 1);
            if (two) angular *= Math.clamp((100-Math.abs(90-degrees))/20., 0, 1);
            double want = hbond(d) + weight * radial(d-1) * angular;
            assertEquals(want, scan.getScore(), 3e-13, smiles);
          }
        }
      }
    }
  }

  @Test void probeSwitches() throws Exception {
    // Only the first receptor atom contributes. For nitrogen the donor H
    // is omitted on purpose to isolate the heavy-atom interaction.
    for (String smiles : List.of("C", "N", "O=C", "[Mg+2]", "[Zn+2]")) {
      var m = explicit(smiles);
      m.getAtomCoordinates(0).set(0,0,0);
      if (smiles.equals("O=C")) m.getAtomCoordinates(1).set(-1,0,0);
      var scan = new ProbeScanning(m, Set.of(0), null);
      var empty = new ProbeScanning(m, Set.of(), null);
      for (Functionality type : Functionality.values()) {
        boolean donor = type == DONOR || type == POS_CHARGE;
        boolean acceptor = type == ACCEPTOR || type == NEG_CHARGE;
        var probe = new Probe(new Coordinates(), type);
        scan.init(probe);
        empty.init(probe);
        for (int step = 15; step <= 60; step++) {
          double r = step / 10.;
          probe.updateCoordinates(new Coordinates(r,0,0));
          double repulsion = profile(r, 0,20, 3.2,.05, 5,0);
          double buried = profile(r, 0,20, 3.4,0, 3.6,-.1, 4.5,-.1, 5.5,0);
          double nonpolar = profile(r, 0,20, 3.4,0, 3.6,-.4, 4.5,-.4, 5.5,0);
          double metal = profile(r, 0,20, 1.4,0, 2.2,-1, 2.6,-1, 2.8,0)
              - (type == NEG_CHARGE ? 12 : 6) * Math.clamp((3-r)/.4, 0, 1);
          double want = switch (smiles) {
            case "C" -> donor || acceptor ? buried : nonpolar;
            case "N" -> donor ? repulsion : acceptor ? hbond(r) : buried;
            case "O=C" -> donor ? hbond(r) - 3*radial(r-1) : acceptor ? repulsion : buried;
            default -> donor ? repulsion : acceptor ? metal : buried;
          };
          assertEquals(want, scan.getScore(), 3e-13, smiles + " " + type);
          assertEquals(0, empty.getScore());
        }
      }
    }
  }
}
