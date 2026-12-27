import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class TerminalAcceptorGradientTest {
  // phesamath-005
  private static final boolean PIN = true;
  private static final double[] LINE = {-1.46, 0, 0, 0, 0, 0, 1.2, 0, 0};

  private static StereoMolecule molecule(String smiles, boolean explicit) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(5);
    var m = parser.parseMolecule(smiles);
    if (explicit) ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static AcceptorPoint acceptor(StereoMolecule m, int index) {
    var matches =
        PharmacophoreCalculator.getPharmacophorePoints(m).stream()
            .filter(p -> p instanceof AcceptorPoint && p.getCenterID() == index)
            .toList();
    assertEquals(1, matches.size());
    var a = (AcceptorPoint) matches.get(0);
    assertEquals(0, a.getAcceptorID());
    return a;
  }

  private static double score(AcceptorPoint a, double[] v, Coordinates d, double sim) {
    Coordinates[] xyz = new Coordinates[v.length / 3];
    for (int i = 0; i < xyz.length; i++)
      xyz[i] = new Coordinates(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
    a.updateCoordinates(xyz);
    var g = new PPGaussian(6, a);
    return sim * g.getSimilarity(g, d);
  }

  private static void differences(
      AcceptorPoint a, double[] v, Coordinates d, double sim, double[] expected) {
    for (double h : new double[] {1e-5, 5e-6})
      for (int i = 0; i < v.length; i++) {
        double[] high = v.clone(), low = v.clone();
        high[i] += h;
        low[i] -= h;
        assertEquals(
            expected[i], (score(a, high, d, sim) - score(a, low, d, sim)) / (2 * h), 3e-10);
      }
    score(a, v, d, sim);
  }

  @Test
  void nitrile() throws Exception {
    var a = acceptor(molecule("CC#N", false), 2);
    var d = new Coordinates(.8, .6, 0);
    assertEquals(.7, score(a, LINE, d, .75), 1e-15);
    double[] exact = {0, 0, 0, 0, -.125, 0, 0, .125, 0};
    // A transverse displacement h turns the terminal bond by atan(h/1.2).
    differences(a, LINE, d, .75, exact);
    double[] g = new double[9];
    a.getDirectionalityDerivativeCartesian(g, LINE, d, .75);
    assertArrayEquals(PIN ? new double[] {0, 0, 0, -.2, -.15, 0, .2, .15, 0} : exact, g, 1e-14);
  }

  private record Probe(String smiles, int neighbour, int... sites) {}

  @Test
  void terminalGroups() throws Exception {
    int count = 0, components = 0;
    for (var p :
        List.of(
            new Probe("CC#N", 1, 2),
            new Probe("N#CC", 1, 0),
            new Probe("N#C", 1, 0),
            new Probe("N#Cc1ccccc1", 1, 0),
            new Probe("CS(=O)C", 1, 2),
            new Probe("CS(=O)(=O)C", 1, 2, 3),
            new Probe("CS(=O)(=O)[O-]", 1, 2, 3, 4),
            new Probe("O=P(O)(O)[O-]", 1, 0, 4))) {
      for (boolean explicit : new boolean[] {false, true}) {
        var m = molecule(p.smiles, explicit);
        for (int site : p.sites) {
          var a = acceptor(m, site);
          assertEquals(1, m.getAllConnAtoms(site));
          assertEquals(p.neighbour, m.getConnAtom(site, 0));
          for (double length : new double[] {1, 1.2, 1.5, 2}) {
            // Choose a unit bond axis u and perpendicular unit tangent t.
            double[] u = {2. / 7, -3. / 7, 6. / 7}, t = {3 / sqrt(13), 2 / sqrt(13), 0};
            double[] v = new double[3 * m.getAllAtoms()],
                exact = new double[v.length],
                raw = new double[v.length];
            for (int i = 0; i < m.getAllAtoms(); i++) {
              var c = m.getAtomCoordinates(i);
              v[3 * i] = c.x;
              v[3 * i + 1] = c.y;
              v[3 * i + 2] = c.z;
            }
            double[] ref = new double[3];
            for (int k = 0; k < 3; k++) {
              int start = 3 * p.neighbour + k, end = 3 * site + k;
              v[end] = v[start] + length * u[k];
              ref[k] = .8 * u[k] + .6 * t[k];
              exact[end] = .15 * t[k] / length;
              exact[start] = -exact[end];
              raw[end] = .25 * ref[k];
              raw[start] = -raw[end];
            }
            var d = new Coordinates(ref[0], ref[1], ref[2]);
            assertEquals(.7, score(a, v, d, .75), 1e-14);
            double[] g = new double[v.length], before = v.clone();
            a.getDirectionalityDerivativeCartesian(g, v, d, .75);
            assertArrayEquals(before, v);
            assertArrayEquals(PIN ? raw : exact, g, 1e-14);
            differences(a, v, d, .75, exact);
            components += 2 * v.length;
            count++;
          }
        }
      }
    }
    assertEquals(96, count);
    assertEquals(3672, components);
  }

  @Test
  void coordinateOrder() throws Exception {
    var a = acceptor(molecule("CC#N", false), 2);
    var d = new Coordinates(.8, .6, 0);
    score(a, LINE, d, .75);
    a.updateAtomIndices(new int[] {1, 2, 0});
    // The cached direction points along x. The supplied bond points along y.
    double[] v = {1, 4, 3, -3, 0, 2, 1, 2, 3};
    double[] grad = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    a.getDirectionalityDerivativeCartesian(grad, v, d, .75);
    double x = PIN ? .2 : .1, y = PIN ? .15 : 0;
    assertArrayEquals(new double[] {x, y, 0, 4, 5, 6, -x, -y, 0}, grad, 1e-14);
    assertEquals(1, a.getDirectionality().x);
    double[] zero = new double[9];
    a.getDirectionalityDerivativeCartesian(grad, zero, d, .75);
    assertArrayEquals(new double[] {x, y, 0, 4, 5, 6, -x, -y, 0}, grad, 1e-14);
  }

  @Test
  void branchControls() throws Exception {
    var carbonyl = molecule("CC(=O)C", true);
    var lonePairs =
        PharmacophoreCalculator.getPharmacophorePoints(carbonyl).stream()
            .filter(p -> p instanceof AcceptorPoint && p.getCenterID() == 2)
            .map(p -> ((AcceptorPoint) p).getAcceptorID())
            .sorted()
            .toList();
    assertEquals(List.of(1, 2), lonePairs);
    // Translating every atom cannot turn either of the multi-neighbour vectors.
    for (String s : List.of("CO", "CN(C)C")) {
      var m = molecule(s, true);
      var a = acceptor(m, 1);
      int n = s.equals("CO") ? 2 : 3;
      assertEquals(n, m.getAllConnAtoms(1));
      double[] g = new double[3 * m.getAllAtoms()];
      double[] v = new double[g.length];
      for (int i = 0; i < m.getAllAtoms(); i++) {
        var p = m.getAtomCoordinates(i);
        v[3 * i] = p.x;
        v[3 * i + 1] = p.y;
        v[3 * i + 2] = p.z;
      }
      a.getDirectionalityDerivativeCartesian(g, v, new Coordinates(1, 2, -3), 3);
      for (int k = 0; k < 3; k++) {
        double sum = 0;
        for (int j = k; j < g.length; j += 3) sum += g[j];
        assertEquals(0, sum, 1e-13);
      }
    }
  }
}
