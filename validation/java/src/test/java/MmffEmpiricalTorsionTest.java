import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffEmpiricalTorsionTest {
  // Terminal and central indices in SMILES order, central types, kcal/mol.
  private record Probe(
      String smiles, int i, int j, int k, int l, int tj, int tk, double v2, double v3) {}

  private static final List<Probe> CASES =
      List.of(
          // A: a linear center suppresses torsion.
          new Probe("CC#C-NC", 0, 1, 2, 3, 4, 4, 0, 0),
          // B: aromatic valence 3/4 halves beta. A pi lone pair changes 0.5 to 0.3.
          new Probe("c1[nH+][nH]cc1", 0, 1, 2, 3, 81, 81, 6 * .5 * 2, 0),
          new Probe("c1[nH+][nH]nc1", 2, 3, 4, 0, 79, 64, 3 * .5 * 2, 0),
          new Probe("c1[nH+]scc1", 0, 1, 2, 3, 81, 44, 6 * .3 * sqrt(2 * 1.25), 0),
          new Probe("c1[n+]([O-])[nH]cc1", 0, 1, 3, 4, 82, 39, 3 * .3 * 2, 0),
          // C: formal double bonds.
          new Probe("CP=PC", 0, 1, 2, 3, 75, 75, 6 * 1.25, 0),
          new Probe("CP=NC", 0, 1, 2, 3, 75, 62, 6 * .4 * sqrt(1.25 * 2), 0),
          // D: two four-coordinate centers give nine terminal pairs.
          new Probe("C1CC1-[SiH2]C", 1, 2, 3, 4, 22, 19, 0, sqrt(2.12 * 1.22) / 9),
          new Probe("CP(=O)(C)-[SiH2]C", 0, 1, 4, 5, 25, 19, 0, sqrt(2.4 * 1.22) / 9),
          // E/F: only one four-coordinate center. Test both active and suppressed terms.
          new Probe("CO-[NH2+]C", 0, 1, 2, 3, 6, 34, 0, sqrt(.2 * 1.5) / 3),
          new Probe("CP-C1CC1", 0, 1, 2, 3, 26, 22, 0, sqrt(2.4 * 2.12) / 6),
          new Probe("C1CC1-N=C", 1, 2, 3, 4, 22, 9, 0, 0),
          new Probe("CC(=O)-[SiH2]C", 0, 1, 3, 4, 3, 19, 0, 0),
          // G: lone pairs, conjugated centers and second/third period changes.
          new Probe("N#CN-N(C)C(=O)C", 1, 2, 3, 4, 43, 10, 0, 0),
          new Probe("C[N+](=O)-N(C)C(=O)C", 0, 1, 3, 4, 67, 10, 6 * .5 * 2, 0),
          // The rule uses zero-based period keys. Only P/S both use key 2 here.
          new Probe("N#CN-N=C", 1, 2, 3, 4, 43, 9, 6 * .15 * 2, 0),
          new Probe("CP-S(=O)C", 0, 1, 2, 3, 26, 17, 6 * .3 * 1.25, 0),
          new Probe("CP-N=C", 0, 1, 2, 3, 26, 9, 6 * .15 * sqrt(1.25 * 2), 0),
          new Probe("CS(=O)-C(=O)[O-]", 0, 1, 3, 4, 17, 41, 6 * .4 * sqrt(1.25 * 2), 0),
          new Probe("CS(=O)-S(=O)C", 0, 1, 3, 4, 17, 17, 6 * .15 * 1.25, 0),
          // H: oxygen and sulfur give a negative second harmonic.
          new Probe("CO[OH+]C", 0, 1, 2, 3, 6, 49, -2, 0),
          new Probe("CS[OH+]C", 0, 1, 2, 3, 15, 49, -sqrt(8 * 2), 0),
          // Residual coordination rule.
          new Probe("N#C[N-]-NC", 1, 2, 3, 4, 62, 8, 0, 1.5 / 2),
          new Probe("N#CN-P(C)C", 1, 2, 3, 4, 43, 26, 0, sqrt(1.5 * 2.4) / 4),
          new Probe("N#C[N-]-OC", 1, 2, 3, 4, 62, 6, 0, sqrt(1.5 * .2)));

  private static MMFFMolecule molecule(String s) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(7);
    var m = parser.parseMolecule(s);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  @Test
  void centralPairs() throws Exception {
    // Wildcards can change the terminal types, never the central ones.
    for (String file : List.of("torsion", "94s/torsion", "94s/torsionPlus")) {
      Set<Integer> pairs = new HashSet<>();
      try (var in =
          Tables.class.getResourceAsStream("/resources/forcefield/mmff94/" + file + ".csv")) {
        assertNotNull(in);
        String[] lines = new String(in.readAllBytes(), StandardCharsets.US_ASCII).split("\\R");
        assertEquals(file.endsWith("Plus") ? 930 : 926, lines.length - 2);
        String variant = file.equals("torsion") ? MMFF94 : file.endsWith("Plus") ? MMFF94SPLUS : MMFF94S;
        var loaded = Tables.newMMFF94(variant).torsion;
        assertEquals(lines.length - 2, loaded.length());
        for (int r = 2; r < lines.length; r++) {
          String[] row = lines[r].split(",");
          int j = Integer.parseInt(row[2]), k = Integer.parseInt(row[3]);
          assertEquals(j, loaded.get(r - 2, 2));
          assertEquals(k, loaded.get(r - 2, 3));
          pairs.add(100 * j + k);
          pairs.add(100 * k + j);
        }
      }
      for (Probe p : CASES) assertFalse(pairs.contains(100 * p.tj + p.tk), p.smiles);
      assertFalse(pairs.contains(8276));
      assertTrue(pairs.contains(1515));
    }
  }

  @Test
  void aromaticClassControl() throws Exception {
    // A graph-aromatic bond need not connect two types with the MMFF aromatic flag.
    var m = molecule("c1[n+]([O-])[n-]cc1");
    assertTrue(m.isAromaticBond(m.getBond(1, 3)));
    assertEquals(82, m.getAtomType(1));
    assertEquals(76, m.getAtomType(3));
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      Tables t = Tables.newMMFF94(variant);
      assertTrue(t.atom.arom(82));
      assertFalse(t.atom.arom(76));
      assertEquals(1, t.atom.mltb(82));
      assertEquals(1, t.atom.pilp(76));
      for (var term :
          List.of(new TorsionAngle(t, m, 0, 1, 3, 4), new TorsionAngle(t, m, 4, 3, 1, 0))) {
        assertEquals(6 * .15 * 2, term.v2, 2e-14);
        assertEquals(0, term.v1);
        assertEquals(0, term.v3);
      }
    }
  }

  @Test
  void activeTerms() throws Exception {
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      Tables t = Tables.newMMFF94(variant);
      for (Probe p : CASES) {
        var m = molecule(p.smiles);
        assertEquals(p.tj, m.getAtomType(p.j), p.smiles);
        assertEquals(p.tk, m.getAtomType(p.k), p.smiles);
        boolean active = p.v2 != 0 || p.v3 != 0;
        for (var term :
            List.of(
                new TorsionAngle(t, m, p.i, p.j, p.k, p.l),
                new TorsionAngle(t, m, p.l, p.k, p.j, p.i))) {
          assertEquals(0, term.v1, p.smiles);
          assertEquals(p.v2, term.v2, 2e-14, p.smiles);
          assertEquals(p.v3, term.v3, 2e-14, p.smiles);
          assertEquals(active, term.nonZero(), p.smiles);
          scan(p, m.getAllAtoms(), term);
        }
        int count = 0;
        for (var a : TorsionAngle.findIn(t, m)) {
          if (a.a1 == p.i && a.a2 == p.j && a.a3 == p.k && a.a4 == p.l
              || a.a1 == p.l && a.a2 == p.k && a.a3 == p.j && a.a4 == p.i) count++;
        }
        assertEquals(active ? 1 : 0, count, p.smiles);
      }
      // A real table match on a chalcogen pair takes priority over rule H.
      var disulfide = new TorsionAngle(t, molecule("CSSC"), 0, 1, 2, 3);
      assertEquals(-1.663, disulfide.v1);
      assertEquals(-8.408, disulfide.v2);
      assertEquals(1.433, disulfide.v3);
    }
  }

  private static void scan(Probe p, int size, TorsionAngle term) {
    for (double phi : new double[] {0, PI / 2, PI, -PI / 2, PI / 3, -.81, .37}) {
      double[] xyz = new double[3 * size];
      xyz[3 * p.i] = -.25;
      xyz[3 * p.i + 1] = 1.3;
      xyz[3 * p.k] = 1.5;
      xyz[3 * p.l] = 2;
      xyz[3 * p.l + 1] = .9 * cos(phi);
      xyz[3 * p.l + 2] = .9 * sin(phi);
      double energy = p.v2 * pow(sin(phi), 2) + p.v3 * pow(cos(1.5 * phi), 2);
      double slope = p.v2 * sin(2 * phi) - 1.5 * p.v3 * sin(3 * phi);
      assertEquals(energy, term.getEnergy(xyz), 1e-13, p.smiles);
      double[] g = new double[xyz.length];
      term.getGradient(xyz, g);
      assertEquals(
          slope,
          xyz[3 * p.l + 1] * g[3 * p.l + 2] - xyz[3 * p.l + 2] * g[3 * p.l + 1],
          1e-13,
          p.smiles);
      // Avoid the pin's separately tracked near-planar branch in the displacement check.
      if (phi == .37 || phi == -.81) {
        double h = 1e-5;
        for (int site : new int[] {p.i, p.j, p.k, p.l})
          for (int axis = 0; axis < 3; axis++) {
            int index = 3 * site + axis;
            double before = xyz[index];
            xyz[index] = before + h;
            double high = term.getEnergy(xyz);
            xyz[index] = before - h;
            double low = term.getEnergy(xyz);
            xyz[index] = before;
            assertEquals((high - low) / (2 * h), g[index], 1e-8, p.smiles);
          }
      }
    }
  }
}
