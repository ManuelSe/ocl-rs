import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.MMFFMolecule;
import com.actelion.research.chem.forcefield.mmff.Tables;
import com.actelion.research.chem.forcefield.mmff.TorsionAngle;
import com.actelion.research.chem.forcefield.mmff.type.Torsion;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class TorsionParameterAuditTest {
  private record V(double one, double two, double three) {
    double energy(double x) {
      return (one * (1 + cos(x)) + two * (1 - cos(2 * x)) + three * (1 + cos(3 * x))) / 2;
    }

    double slope(double x) {
      return (-one * sin(x) + 2 * two * sin(2 * x) - 3 * three * sin(3 * x)) / 2;
    }
  }

  private record Probe(
      String smiles, int a, int b, int c, int d, int type, V standard, V stat, V plus) {
    V expected(String variant) {
      return switch (variant) {
        case MMFF94 -> standard;
        case MMFF94S -> stat;
        case MMFF94SPLUS -> plus;
        default -> throw new IllegalArgumentException(variant);
      };
    }

    double[] positions(int size, double angle) {
      var p = new double[3 * size];
      p[3 * a + 1] = 1;
      p[3 * c] = 1;
      p[3 * d] = 1;
      p[3 * d + 1] = cos(angle);
      p[3 * d + 2] = sin(angle);
      return p;
    }

    double projected(TorsionAngle term, int size, double angle) {
      var g = new double[3 * size];
      term.getGradient(positions(size, angle), g);
      return g[3 * d + 2] * cos(angle) - g[3 * d + 1] * sin(angle);
    }
  }

  private static Probe chain(String smiles, V v) {
    return new Probe(smiles, 0, 1, 2, 3, 0, v, v, v);
  }

  private static final V BUTANE = new V(.103, .681, .332);
  private static final V ZERO = new V(0, 0, 0);
  private static final V C5 = new V(.144, -.547, 1.126);
  private static final V AMIDE = new V(0, 6, 0);

  // RDKit 2025.09.3 for the two standard variants. OCL-specific overrides are data contracts.
  private static final List<Probe> CASES =
      List.of(
          new Probe("CCCC", 0, 1, 2, 3, 0, BUTANE, BUTANE, BUTANE),
          new Probe(
              "CCC(=O)N",
              0,
              1,
              2,
              4,
              0,
              new V(-.927, 1.112, 1.388),
              new V(-.763, 1.244, .986),
              new V(-.763, 1.244, .986)),
          new Probe(
              "CCNC=O",
              0,
              1,
              2,
              3,
              0,
              new V(-1.027, .694, .948),
              new V(-.884, .578, .818),
              new V(-.884, .578, .818)),
          new Probe(
              "CC(=O)NC",
              0,
              1,
              3,
              4,
              0,
              new V(.647, 6.159, .507),
              new V(.831, 6.061, .522),
              new V(.831, 6.061, .522)),
          new Probe(
              "C=CC(=O)N",
              0,
              1,
              2,
              4,
              1,
              new V(.095, 1.583, .38),
              new V(0, 1.599, .38),
              new V(0, 1.599, .38)),
          new Probe("CC(=O)Nc1ccccc1", 1, 3, 4, 5, 0, AMIDE, AMIDE, new V(0, 2.7, 0)),
          new Probe(
              "O=CC1CC1", 0, 1, 2, 3, 0, new V(0, .4, .4), new V(0, .4, .4), new V(0, 4.2, 1.9)),
          new Probe("C1CC1c1ccccc1", 0, 2, 3, 4, 0, ZERO, ZERO, new V(0, .5, -2.8)),
          new Probe("CC(=O)Nc1sccc1", 1, 3, 4, 5, 0, AMIDE, AMIDE, new V(-10.2, 7, 0)),
          chain("C[SiH2][SiH2]C", new V(0, 0, 1.22 / 9)),
          chain("C[SiH2]PC", new V(0, 0, sqrt(1.22 * 2.40) / 6)),
          chain("CC[SiH2]C", new V(0, 0, .15)),
          chain("C[SiH2]SC", new V(0, 0, .255)),
          chain("COOC", new V(0, -2, 0)),
          chain("COSC", new V(0, -4, 0)),
          chain("CSSC", new V(-1.663, -8.408, 1.433)),
          chain("CC#CC", ZERO),
          chain("CC=CC", new V(-.403, 12, 0)),
          new Probe("C1CCC1", 0, 1, 2, 3, 40, ZERO, ZERO, ZERO),
          new Probe("C1CCCC1", 0, 1, 2, 3, 50, C5, C5, C5));

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    assertNotNull(m, smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);

  @Test
  void moleculeParameters() throws Exception {
    for (var variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (var q : CASES) {
        var m = molecule(q.smiles);
        var v = q.expected(variant);
        String label = variant + " " + q.smiles;
        assertEquals(q.type, Torsion.getType(t, m, q.a, q.b, q.c, q.d), label);
        assertEquals(q.type, Torsion.getType(t, m, q.d, q.c, q.b, q.a), label);
        for (var term :
            List.of(
                new TorsionAngle(t, m, q.a, q.b, q.c, q.d),
                new TorsionAngle(t, m, q.d, q.c, q.b, q.a))) {
          assertEquals(v, new V(term.v1, term.v2, term.v3), label);
          assertEquals(!ZERO.equals(v), term.nonZero(), label);
        }
        long count =
            TorsionAngle.findIn(t, m).stream()
                .filter(a -> a.a1 == q.a && a.a2 == q.b && a.a3 == q.c && a.a4 == q.d)
                .count();
        assertEquals(ZERO.equals(v) ? 0 : 1, count, label);
      }
    }
  }

  @Test
  void methylHydrogens() throws Exception {
    var m = molecule("CCNC=O");
    for (var variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      var terms = TorsionAngle.findIn(t, m);
      int count = 0;
      for (int i = m.getAtoms(); i < m.getAllAtoms(); i++) {
        if (m.getConnAtom(i, 0) != 0) continue;
        assertEquals(1, m.getAtomicNo(i));
        var term = new TorsionAngle(t, m, i, 0, 1, 2);
        assertEquals(
            new V(0, 0, variant.equals(MMFF94) ? .427 : .418), new V(term.v1, term.v2, term.v3));
        int h = i;
        assertEquals(
            1,
            terms.stream().filter(a -> a.a1 == 2 && a.a2 == 1 && a.a3 == 0 && a.a4 == h).count());
        count++;
      }
      assertEquals(3, count);
    }
  }

  @Test
  void ordinaryAngles() throws Exception {
    for (var variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (var q : CASES) {
        var m = molecule(q.smiles);
        int n = m.getAllAtoms();
        var v = q.expected(variant);
        for (var term :
            List.of(
                new TorsionAngle(t, m, q.a, q.b, q.c, q.d),
                new TorsionAngle(t, m, q.d, q.c, q.b, q.a))) {
          for (double x :
              new double[] {0, PI, -PI / 2, PI / 2, -PI / 3, PI / 3, -.73, .73, 2e-5, PI - 2e-5}) {
            String label = variant + " " + q.smiles + " " + x;
            assertEquals(v.energy(x), term.getEnergy(q.positions(n, x)), 3e-13, label);
            assertEquals(v.slope(x), q.projected(term, n, x), 3e-13, label);
          }
        }
      }
    }
  }

  @Test
  void nearlyPlanar() throws Exception {
    var q = CASES.get(0);
    var m = molecule(q.smiles);
    var n = m.getAllAtoms();
    var term = new TorsionAngle(Tables.newMMFF94(MMFF94), m, q.a, q.b, q.c, q.d);
    for (double x : new double[] {PI - 5e-6, PI + 5e-6, 5e-6, -5e-6}) {
      double h = 1e-4;
      double difference =
          (term.getEnergy(q.positions(n, x + h)) - term.getEnergy(q.positions(n, x - h))) / (2 * h);
      double expected = BUTANE.slope(x);
      double actual = q.projected(term, n, x);
      assertEquals(expected, difference, 3e-11);
      // force-004: retain the observed magnitude loss and sign until the pin changes.
      assertTrue(abs(actual) < 1e-5 * abs(expected));
      assertEquals(signum(expected * cos(x)), signum(actual));
    }
  }
}
