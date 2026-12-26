import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class PlaneParameterAuditTest {
  private static MMFFMolecule molecule(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  // Coefficients from outofplane.csv and 94s/outofplane.csv, per central atom.
  private record Site(String smiles, int center, int type, int i, int j, int k, double k94, double ks) {}

  private static final List<Site> SITES = List.of(
      new Site("C=O", 0, 3, 1, 2, 3, .103, .103),
      new Site("C=C", 0, 2, 1, 2, 3, .006, .006),
      new Site("CC(=O)N", 1, 3, 0, 2, 3, .129, .129),
      new Site("NC(=O)N", 1, 3, 0, 2, 3, .113, .113),
      new Site("NC=O", 0, 10, 1, 3, 4, -.019, .015),
      new Site("CC(=O)[O-]", 1, 41, 0, 2, 3, .178, .178),
      new Site("c1ccccc1", 0, 37, 1, 5, 6, .015, .015),
      new Site("FC(F)=O", 1, 3, 0, 2, 3, .130, .130),
      new Site("FC(F)=C(F)F", 1, 2, 0, 2, 3, .020, .020),
      new Site("N", 0, 8, 1, 2, 3, 0, 0));

  @Test void parameterSelection() throws Exception {
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      for (var s : SITES) {
        var m = molecule(s.smiles);
        assertEquals(s.type, m.getAtomType(s.center), s.smiles);
        double expected = variant.equals(MMFF94) ? s.k94 : s.ks;
        var neighbors = List.of(s.i, s.j, s.k);
        for (int x : neighbors) {
          assertTrue(m.getBond(s.center, x) >= 0);
          for (int y : neighbors) {
            if (x == y) continue;
            int z = s.i + s.j + s.k - x - y;
            assertEquals(expected, t.oop.getKoop(m, s.center, x, y, z), s.smiles);
            assertEquals(expected, new OutOfPlane(t, m, s.center, x, y, z).getKoop(), s.smiles);
          }
        }
      }
    }
  }

  @Test void permutationSemantics() throws Exception {
    var m = molecule("CC(=O)N");
    var term = new OutOfPlane(Tables.newMMFF94(MMFF94), m, 1, 0, 2, 3);
    for (int c = 0; c < 5; c++)
      for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
          for (int k = 0; k < 5; k++) {
            int[] sorted = {i, j, k};
            Arrays.sort(sorted);
            assertEquals(c == 1 && Arrays.equals(sorted, new int[]{0, 2, 3}), term.equals(c, i, j, k));
            assertEquals(c == 1 && i == 0 && j == 2 && k == 3, term.exactly(c, i, j, k));
          }
  }

  @Test void threeTermsPerSite() throws Exception {
    initialize(MMFF94);
    var t = Tables.newMMFF94(MMFF94);
    for (var entry : new TreeMap<>(Map.of("C", 0, "O", 0, "C=O", 1, "N", 1, "C=C", 2,
        "CC(=O)N", 2, "NC(=O)N", 3, "c1ccccc1", 6)).entrySet()) {
      var m = molecule(entry.getKey());
      for (var terms : List.of(OutOfPlane.findIn(t, m), OutOfPlane.findIn(m))) {
        assertEquals(3 * entry.getValue(), terms.size());
        int sites = 0;
        for (int c = 0; c < m.getAllAtoms(); c++) {
          if (m.getAllConnAtoms(c) != 3) continue;
          sites++;
          int x = m.getConnAtom(c, 0), y = m.getConnAtom(c, 1), z = m.getConnAtom(c, 2);
          for (int[] order : new int[][]{{x,y,z},{y,z,x},{z,x,y}}) {
            int count = 0;
            for (var term : terms)
              if (term.exactly(c, order[0], order[1], order[2])
                  || term.exactly(c, order[1], order[0], order[2])) count++;
            assertEquals(1, count);
          }
        }
        assertEquals(entry.getValue(), sites);
      }
    }
  }

  private static void checkFrame(OutOfPlane term, Site s, int atoms, double force, double angle,
      int axis, double scale, boolean hasHydrogen) {
    double[] p = new double[3 * atoms], g = new double[p.length], expected = new double[p.length];
    Arrays.fill(p, 1.25);
    Arrays.fill(g, 0.75);
    Arrays.fill(expected, 0.75);
    int x = axis, y = (axis + 1) % 3, z = (axis + 2) % 3;
    double u = 0.6, v = 0.8, cos = Math.cos(angle), sin = Math.sin(angle);
    p[3*s.i+x] += 2 * scale;
    p[3*s.j+y] += 3 * scale;
    p[3*s.k+x] += 4 * u * cos * scale;
    p[3*s.k+y] += 4 * v * cos * scale;
    p[3*s.k+z] += 4 * sin * scale;
    double energy = 0.5 * 143.9325 * force * angle * angle;
    double d = 143.9325 * force * angle / scale;
    // Tilt each plane axis independently or displace k along its meridian.
    expected[3*s.i+z] -= d * u / 2;
    expected[3*s.j+z] -= d * v / 3;
    expected[3*s.k+x] -= d * u * sin / 4;
    expected[3*s.k+y] -= d * v * sin / 4;
    expected[3*s.k+z] += d * cos / 4;
    expected[3*s.center+x] += d * u * sin / 4;
    expected[3*s.center+y] += d * v * sin / 4;
    expected[3*s.center+z] += d * (u / 2 + v / 3 - cos / 4);
    double[] before = p.clone();
    assertEquals(energy, term.getEnergy(p), 5e-14);
    var detail = new StringBuilder();
    assertEquals(hasHydrogen ? 0 : energy, term.getEnergy(p, detail, "unit", true), 5e-14);
    if (hasHydrogen) assertEquals("", detail.toString());
    else assertTrue(detail.toString().startsWith("unit\toutOfPlane\t"));
    term.getGradient(p, g);
    assertArrayEquals(expected, g, 8e-14);
    assertArrayEquals(before, p);
  }

  @Test void tiltedSites() throws Exception {
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      for (var s : SITES) {
        var m = molecule(s.smiles);
        double force = variant.equals(MMFF94) ? s.k94 : s.ks;
        boolean hydrogen = switch (s.smiles) {
          case "C=O", "C=C", "NC=O", "c1ccccc1", "N" -> true;
          default -> false;
        };
        for (int i : List.of(s.i, s.j, s.k))
          for (int j : List.of(s.i, s.j, s.k)) {
            if (i == j) continue;
            int k = s.i + s.j + s.k - i - j;
            var frame = new Site(s.smiles, s.center, s.type, i, j, k, s.k94, s.ks);
            var term = new OutOfPlane(t, m, s.center, i, j, k);
            for (double scale : new double[]{0.5, 1, 2})
              for (int axis = 0; axis < 3; axis++)
                for (int degrees : new int[]{-60, -30, -1, 0, 1, 30, 60})
                  checkFrame(term, frame, m.getAllAtoms(), force, Math.toRadians(degrees), axis, scale, hydrogen);
          }
      }
    }
  }
}
