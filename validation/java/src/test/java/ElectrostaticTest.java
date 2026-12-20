import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static com.actelion.research.chem.forcefield.mmff.Separation.Relation.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ElectrostaticTest {
  private static StereoMolecule salt() {
    var m = Runner.parse("[Na+].[Cl-]");
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(0, 3, 4);
    return m;
  }

  @Test
  void bufferedPair() throws Exception {
    var mol = new MMFFMolecule(salt());
    for (boolean distance : new boolean[] {false, true})
      for (var relation : List.of(ONE_X, ONE_FOUR))
        for (double q : new double[] {-1, 0, .375})
          for (double permittivity : new double[] {1, 4, 80})
            for (double r : new double[] {2, 5, 12}) {
              var term = new Electrostatic(mol, 0, 1, relation, 1, q, distance, permittivity);
              var pos = new double[] {1, 2, -3, 1, 2 + 0.6 * r, -3 + 0.8 * r};
              int power = distance ? 2 : 1;
              double k = 332.0716 * q * (relation == ONE_FOUR ? .75 : 1) / permittivity;
              double expected = k / Math.pow(r + .05, power);
              double slope = -power * expected / (r + .05);
              assertEquals(expected, term.getEnergy(pos), 2e-13);
              var detail = new StringBuilder();
              EnergyTerm api = term;
              assertEquals(expected, api.getEnergy(pos, detail, "pair", true), 2e-13);
              assertTrue(detail.toString().startsWith("pair\telectrostatic\t"));
              assertEquals(q / permittivity, term.charge_term);
              var gradient = new double[] {1, 2, 3, -4, -5, -6};
              term.getGradient(pos, gradient);
              double[] want = {
                1, 2 - .6 * slope, 3 - .8 * slope, -4, -5 + .6 * slope, -6 + .8 * slope
              };
              assertArrayEquals(want, gradient, 3e-13);
              MechanicsTest.derivative(term, pos);
            }
  }

  @Test
  void constructorAndCutoffs() throws Exception {
    initialize(MMFF94);
    var m = salt();
    var mm = new MMFFMolecule(m);
    var sep = new Separation(mm);
    var tables = table(MMFF94);
    assertEquals(ONE_X, sep.get(0, 1));
    assertEquals(ONE_ONE, sep.get(1, 1));
    var defaults = Electrostatic.findIn(tables, mm, sep);
    assertEquals(1, defaults.size());
    var term = new Electrostatic(mm, 0, 1, ONE_X, 1, -1);
    assertFalse(term.distModel);
    var p = new double[] {0, 0, 0, 0, 3, 4};
    assertEquals(-332.0716 / 5.05, term.getEnergy(p), 1e-13);
    assertEquals(term.getEnergy(p), defaults.getFirst().getEnergy(p));
    for (double cutoff : new double[] {Math.nextDown(5.0), 5, Math.nextUp(5.0), 100})
      for (String dielectric : new String[] {"constant", "distance", "other"}) {
        Map<String, Object> options = new HashMap<>();
        options.put("nonbonded cutoff", cutoff);
        options.put("dielectric model", dielectric);
        options.put("dielectric constant", 4.0);
        options.put("van der waals", false);
        var field = new ForceFieldMMFF94(salt(), MMFF94, options);
        boolean squared = dielectric.equals("distance");
        var terms = Electrostatic.findIn(tables, mm, sep, cutoff, squared, 4);
        assertEquals(cutoff > 5 ? 1 : 0, terms.size());
        double want = cutoff > 5 ? -332.0716 / (4 * Math.pow(5.05, squared ? 2 : 1)) : 0;
        assertEquals(want, field.getTotalEnergy(), 1e-13);
        assertEquals(want, field.getTotalEnergy(p), 1e-13);
        assertEquals(want, field.getTotalEnergy(new StringBuilder(), true), 1e-13);
        // Membership is fixed by construction even if coordinates are replaced.
        var close = p.clone();
        close[4] = 0;
        double moved = cutoff > 5 ? -332.0716 / (4 * Math.pow(4.05, squared ? 2 : 1)) : 0;
        assertEquals(moved, field.getTotalEnergy(close), 1e-13);
        assertEquals(want, field.getTotalEnergy(), 1e-13);
        options.put("electrostatic", false);
        var none = new ForceFieldMMFF94(salt(), MMFF94, options);
        assertEquals(0, none.getTotalEnergy());
      }
  }

  @Test
  void graphSeparation() throws Exception {
    var tables = Tables.newMMFF94(MMFF94);
    for (String smiles :
        List.of(
            "O.O",
            "CCO",
            "C1CC1",
            "C1CCC1",
            "C1CCCC1",
            "C1CCCCC1",
            "C1CCCCCC1",
            "c1ccccc1",
            "CC(C)(C)C",
            "CC(=O)O",
            "C1CC2CCC1C2")) {
      var source = Runner.parse(smiles);
      org.openmolecules.chem.conf.gen.ConformerGenerator.addHydrogenAtoms(source);
      source.ensureHelperArrays(StereoMolecule.cHelperCIP);
      var m = new MMFFMolecule(source);
      int n = m.getAllAtoms();
      var distance = new int[n][n];
      for (int i = 0; i < n; i++) {
        Arrays.fill(distance[i], n + 1);
        distance[i][i] = 0;
      }
      for (int b = 0; b < m.getAllBonds(); b++) {
        int i = m.getBondAtom(0, b), j = m.getBondAtom(1, b);
        distance[i][j] = distance[j][i] = 1;
      }
      for (int k = 0; k < n; k++)
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++)
            distance[i][j] = Math.min(distance[i][j], distance[i][k] + distance[k][j]);
      var sep = new Separation(m);
      var expected = new HashSet<SortedPair>();
      var charged = new HashSet<SortedPair>();
      double[] q = com.actelion.research.chem.forcefield.mmff.type.Charge.getCharges(tables, m);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          int d = distance[i][j];
          var rel =
              switch (d) {
                case 0 -> ONE_ONE;
                case 1 -> ONE_TWO;
                case 2 -> ONE_THREE;
                case 3 -> ONE_FOUR;
                default -> ONE_X;
              };
          assertEquals(rel, sep.get(i, j), smiles);
          var key = new SortedPair(j, i);
          assertEquals(rel, sep.get(key));
          if (d > 2) {
            expected.add(key);
            if (Math.abs(q[i]) > 1e-5 && Math.abs(q[j]) > 1e-5) charged.add(key);
          }
        }
      var actual = new HashSet<SortedPair>();
      for (var term : VanDerWaals.findIn(tables, m, sep, 100))
        assertTrue(actual.add(new SortedPair(term.a1, term.a2)));
      assertEquals(expected, actual, smiles);
      actual.clear();
      for (var term : Electrostatic.findIn(tables, m, sep)) {
        assertTrue(actual.add(new SortedPair(term.a1, term.a2)));
        assertEquals(distance[term.a1][term.a2] == 3 ? ONE_FOUR : ONE_X, term.rel);
      }
      assertEquals(charged, actual, smiles);
    }
  }

  @Test
  void pairKeys() {
    var set = new TreeSet<SortedPair>();
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++) {
        var p = new SortedPair(i, j);
        var q = new SortedPair(j, i);
        assertEquals(Math.max(i, j), p.a);
        assertEquals(Math.min(i, j), p.b);
        assertEquals(p.a + "," + p.b, p.toString());
        assertTrue(p.equals(q));
        assertFalse(p.equals(null));
        assertFalse(p.equals(p.toString()));
        assertEquals(q.hashCode(), p.hashCode());
        assertEquals(0, p.compareTo(q));
        set.add(p);
      }
    assertEquals(136, set.size());
    var first = new SortedPair(2, 1);
    var second = new SortedPair(3, 0);
    // The XOR hash on the pin deliberately permits collisions.
    assertEquals(3, first.hashCode());
    assertEquals(first.hashCode(), second.hashCode());
    assertNotEquals(first, second);
    var map = new java.util.HashMap<SortedPair, String>();
    map.put(first, "first");
    map.put(second, "second");
    assertEquals("first", map.get(new SortedPair(1, 2)));
    assertEquals("second", map.get(new SortedPair(0, 3)));
    int rank = 0;
    for (var p : set) assertEquals(rank++, p.a * (p.a + 1) / 2 + p.b);
  }
}
