import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.ForceField;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmffBondStretchTest {
  private static final Map<String, Object> ONLY_BONDS =
      Map.of(
          "angle bend",
          false,
          "electrostatic",
          false,
          "out of plane",
          false,
          "stretch bend",
          false,
          "torsion angle",
          false,
          "van der waals",
          false);

  // Methanol atom order C, O, H, H, H, H. Last H is attached to O.
  private static StereoMolecule alcohol() {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 8, 1, 1, 1, 1}) m.addAtom(z);
    for (int i = 1; i < 6; i++) m.addBond(i == 5 ? 1 : 0, i, cBondTypeSingle);
    m.ensureHelperArrays(cHelperNeighbours);
    return m;
  }

  private static double energy(double k, double d) {
    return 143.9325 * k * (d * d / 2 - Math.pow(d, 3) + 7 * Math.pow(d, 4) / 6);
  }

  private static double slope(double k, double d) {
    return 143.9325 * k * (d - 3 * d * d + 14 * d * d * d / 3);
  }

  @Test
  void radialLaw() throws Exception {
    var m = new MMFFMolecule(alcohol());
    double[] k = {5.047, 4.766, 4.766, 4.766, 7.794};
    double[] r = {1.418, 1.093, 1.093, 1.093, 0.972};
    for (var variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      initialize(variant);
      Tables t = table(variant);
      var terms = BondStretch.findIn(t, m);
      assertEquals(5, terms.size());
      for (int b = 0; b < 5; b++) {
        int a = b == 4 ? 1 : 0, c = b + 1;
        for (var term :
            List.of(terms.get(b), new BondStretch(t, m, b), new BondStretch(t, m, c, a))) {
          assertEquals(k[b], term.kb);
          assertEquals(r[b], term.r0);
          for (double d : new double[] {-0.12, 0, 0.12})
            for (double[] u :
                new double[][] {
                  {1, 0, 0}, {0, -1, 0}, {0, 0, 1}, {0.6, 0.8, 0}, {0.48, -0.64, 0.6}
                }) {
              double[] p = new double[18];
              Arrays.fill(p, -3.25);
              for (int j = 0; j < 3; j++) p[3 * c + j] += (r[b] + d) * u[j];
              double[] before = p.clone(), gradient = new double[18], expected = new double[18];
              Arrays.fill(gradient, 0.25);
              Arrays.fill(expected, 0.25);
              for (int j = 0; j < 3; j++) {
                double value = u[j] * slope(k[b], d);
                expected[3 * a + j] -= value;
                expected[3 * c + j] += value;
              }
              assertEquals(energy(k[b], d), term.getEnergy(p), 1e-12);
              term.getGradient(p, gradient);
              assertArrayEquals(expected, gradient, 2e-12);
              assertArrayEquals(before, p);
              double h = 1e-5;
              for (int index :
                  new int[] {3 * a, 3 * a + 1, 3 * a + 2, 3 * c, 3 * c + 1, 3 * c + 2}) {
                double[] p1 = p.clone(), p2 = p.clone();
                p1[index] += h;
                p2[index] -= h;
                double estimate = (term.getEnergy(p1) - term.getEnergy(p2)) / (2 * h);
                assertEquals(expected[index] - 0.25, estimate, 3e-7);
              }
            }
        }
      }
    }
  }

  @Test
  void fieldAndDetail() throws Exception {
    initialize(MMFF94);
    var m = alcohol();
    var f = new ForceFieldMMFF94(m, MMFF94, ONLY_BONDS);
    ForceField api = f;
    double[] pos = {0, 0, 0, 1.43, 0, 0, -1.1, 0, 0, 0, 1.1, 0, 0, 0, 1.1, 1.43, -0.98, 0};
    double heavy = energy(5.047, 0.012);
    double total = heavy + 3 * energy(4.766, 0.007) + energy(7.794, 0.008);
    f.setState(pos);
    double[] p = api.getCurrentPositions();
    pos[0] = 99;
    assertEquals(0, p[0]);
    p[0] = 42;
    assertEquals(0, api.getCurrentPositions()[0]);
    assertEquals(total, api.getTotalEnergy(), 1e-12);
    var detail = new StringBuilder();
    assertEquals(heavy, f.getTotalEnergy(detail, true), 1e-12);
    var rows = detail.toString().lines().toList();
    assertEquals(2, rows.size());
    assertEquals("no\ttype\tis_property\topt_property\tatoms\tenergy", rows.get(0));
    String[] cells = rows.get(1).split("\t");
    assertArrayEquals(
        new String[] {"1", "bondStretch", "1.43", "1.418", "0,1"}, Arrays.copyOf(cells, 5));
    assertEquals(heavy, Double.parseDouble(cells[5]), 1e-6);
    detail.setLength(0);
    assertEquals(total, f.getTotalEnergy(detail, false), 1e-12);
    assertEquals(6, detail.toString().lines().count());
    var direct = new BondStretch(table(MMFF94), f.getMMFFMolecule(), 1, 5);
    detail.setLength(0);
    assertEquals(0, direct.getEnergy(api.getCurrentPositions(), detail, "OH", true));
    assertTrue(detail.isEmpty());
    assertEquals(
        energy(7.794, 0.008),
        direct.getEnergy(api.getCurrentPositions(), detail, "OH", false),
        1e-12);
    assertTrue(detail.toString().startsWith("OH\tbondStretch\t0.98\t0.972\t1,5\t"));
    assertEquals(0.1, api.updateGradient());
    api.setFixedAtoms(new int[] {0});
    api.zeroGradient();
    double[] aggregate = new double[18];
    f.addGradient(aggregate);
    assertEquals(0.1 * slope(7.794, 0.008), -aggregate[16], 1e-12);
    assertEquals(0.1 * (slope(4.766, 0.007) - slope(5.047, 0.012)), aggregate[0], 1e-12);
  }

  @Test
  void tableRegistry() {
    String key = "MmffBondStretchTest-private";
    assertNull(table(key));
    var first = Tables.newMMFF94(MMFF94);
    try {
      loadTable(key, first);
      loadTable(key, Tables.newMMFF94(MMFF94S));
      assertSame(first, table(key));
    } finally {
      mTables.remove(key);
    }
  }
}
