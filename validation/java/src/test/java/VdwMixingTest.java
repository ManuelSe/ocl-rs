import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class VdwMixingTest {
  // Decimal mixing rules on rows 1/5 (methane) and 70/31 (water).
  private static final double[] R = {
    3.852401866418029, 3.275768748270286, 3.465278509190361, 2.7918234927975543
  };
  private static final double[] EPS = {
    .07081934765711165, .03306703754626389, .03252035968070655, .02113945389620095
  };

  private static void exercise(String smiles) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(19);
    var source = parser.parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(source);
    source.ensureHelperArrays(Molecule.cHelperCIP);
    var m = new MMFFMolecule(source);
    var t = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    assertEquals(8, m.getAllAtoms());
    int[] site = new int[8], counts = new int[4];
    for (int i = 0; i < 8; i++) {
      boolean h = m.getAtomicNo(i) == 1;
      int element = m.getAtomicNo(h ? m.getConnAtom(i, 0) : i);
      assertTrue(element == 6 || element == 8);
      site[i] = (element == 6 ? 0 : 2) + (h ? 1 : 0);
      assertEquals(new int[] {1, 5, 70, 31}[site[i]], m.getAtomType(i));
    }
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++) {
        if (site[i] / 2 == site[j] / 2) continue;
        int k = 2 * Math.min(site[i], site[j]) + Math.max(site[i], site[j]) - 2;
        counts[k]++;
        var term = new VanDerWaals(t, m, i, j);
        assertEquals(R[k], term.rstar_ij, 2e-14);
        assertEquals(EPS[k], term.well_depth, 2e-14);
        for (double q : new double[] {.75, 1.25, 2}) {
          // In coordinates scaled by R*, use v=(2,-3,6)/7.
          double[] v = {2. / 7, -3. / 7, 6. / 7};
          double[] coords = new double[24], g = new double[24];
          for (int d = 0; d < 3; d++) {
            coords[3 * i + d] = d - 1;
            coords[3 * j + d] = d - 1 + q * R[k] * v[d];
          }
          double u = Math.pow(107 / (100 * q + 7), 7);
          double w = 112 / (100 * Math.pow(q, 7) + 12);
          double e = EPS[k] * u * (w - 2);
          double slope =
              -7
                  * EPS[k]
                  * u
                  / R[k]
                  * ((w - 2) / (q + .07) + w * Math.pow(q, 6) / (Math.pow(q, 7) + .12));
          for (int a = 0; a < 24; a++) g[a] = (a - 12) / 16.;
          double[] expected = g.clone(), before = coords.clone();
          for (int d = 0; d < 3; d++) {
            expected[3 * i + d] -= v[d] * slope;
            expected[3 * j + d] += v[d] * slope;
          }
          assertEquals(e, term.getEnergy(coords), 5e-13);
          assertEquals(k == 0 ? e : 0., term.getEnergy(coords, null, null, true), 5e-13);
          term.getGradient(coords, g);
          assertArrayEquals(expected, g, 5e-13);
          assertArrayEquals(before, coords);
        }
      }
    assertArrayEquals(new int[] {2, 4, 8, 16}, counts);
  }

  @Test
  void methaneFirst() throws Exception {
    exercise("C.O");
  }

  @Test
  void waterFirst() throws Exception {
    exercise("O.C");
  }
}
