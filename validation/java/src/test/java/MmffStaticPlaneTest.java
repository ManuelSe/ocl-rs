import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffStaticPlaneTest {
  // mmffparam-001. OCL's static carbon coefficient differs from MMFF94s.
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);
  private static final List<String> AROMATICS = List.of("c1ccc(-c2ccoc2)cc1", "c1ccc(-c2ccsc2)cc1");

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    assertNotNull(m, smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  // Projection of the derivative of a signed out-of-plane bend. Both
  // reference vectors have unit length. The probe is lifted by angle x.
  private static void probe(
      OutOfPlane term, int size, int a, int b, int c, double k, String label) {
    for (double x : new double[] {-.5, 0, .5}) {
      double[] p = new double[size];
      p[3 * a] = 1;
      p[3 * b + 1] = 1;
      p[3 * c] = .6 * Math.cos(x);
      p[3 * c + 1] = .8 * Math.cos(x);
      p[3 * c + 2] = Math.sin(x);
      assertEquals(.5 * 143.9325 * k * x * x, term.getEnergy(p), 4e-15, label);
      double[] g = new double[size];
      term.getGradient(p, g);
      double along =
          (.6 * g[3 * c] + .8 * g[3 * c + 1]) * (-Math.sin(x)) + g[3 * c + 2] * Math.cos(x);
      assertEquals(143.9325 * k * x, along, 2e-14, label);
    }
  }

  private static void check(
      Tables t, MMFFMolecule m, int center, int i, int j, int l, double k, String label) {
    assertEquals(3, m.getAllConnAtoms(center));
    for (int a : List.of(i, j, l)) {
      assertTrue(m.getBond(center, a) >= 0, label);
      for (int b : List.of(i, j, l)) {
        if (a == b) continue;
        int c = i + j + l - a - b;
        assertEquals(k, t.oop.getKoop(m, center, a, b, c), label);
        var term = new OutOfPlane(t, m, center, a, b, c);
        assertEquals(k, term.getKoop(), label);
        probe(term, 3 * m.getAllAtoms(), a, b, c, k, label);
      }
    }
    var terms = OutOfPlane.findIn(t, m).stream().filter(o -> o.equals(center, i, j, l)).toList();
    assertEquals(3, terms.size());
    for (var term : terms) assertEquals(k, term.getKoop(), label);
  }

  @Test
  void phenylSubstitutedCarbon() throws Exception {
    for (String smiles : AROMATICS) {
      var m = molecule(smiles);
      assertArrayEquals(
          new int[] {37, 64, 63, 64},
          new int[] {m.getAtomType(3), m.getAtomType(4), m.getAtomType(8), m.getAtomType(5)});
      for (String name : VARIANTS) {
        var t = Tables.newMMFF94(name);
        double expected = PIN && !name.equals(MMFF94) ? -.010 : -.011;
        check(t, m, 4, 3, 8, 5, expected, name + " " + smiles);
        assertEquals(expected, t.oop.getKoop(105));
      }
    }
  }

  private record Nitrogen(
      int row, String smiles, int center, int i, int j, int l, double standard) {}

  @Test
  void nitrogenChangesAndAdjacentCarbons() throws Exception {
    // RDKit 2026.03.4 and the two corresponding Merck tables shipped
    // with Open Babel 3.1.1. Rows 38 and 66 are wildcard assignments.
    var sites =
        List.of(
            new Nitrogen(38, "ONC=O", 1, 2, 0, 5, -.020),
            new Nitrogen(39, "CN(C)C=O", 1, 0, 2, 3, -.020),
            new Nitrogen(40, "CN(O)C=O", 1, 0, 3, 2, -.033),
            new Nitrogen(41, "CNC=O", 1, 0, 2, 7, -.020),
            new Nitrogen(42, "O=CNC=O", 2, 1, 3, 6, -.030),
            new Nitrogen(43, "NC=O", 0, 1, 3, 4, -.019),
            new Nitrogen(66, "CNC=N", 1, 0, 2, 7, -.005),
            new Nitrogen(67, "CNc1ccccc1", 1, 0, 11, 2, -.006),
            new Nitrogen(68, "C=CN", 2, 1, 6, 7, -.007),
            new Nitrogen(69, "NC=N", 0, 1, 3, 4, -.007),
            new Nitrogen(70, "Nc1ccccc1", 0, 7, 8, 1, .004));
    for (String name : VARIANTS) {
      var t = Tables.newMMFF94(name);
      for (var n : sites) {
        var m = molecule(n.smiles);
        int type = n.row < 66 ? 10 : 40;
        assertEquals(type, m.getAtomType(n.center));
        double expected = name.equals(MMFF94) ? n.standard : type == 10 ? .015 : .030;
        assertEquals(expected, t.oop.getKoop(n.row), n.smiles);
        int[] actual = {m.getAtomType(n.i), type, m.getAtomType(n.j), m.getAtomType(n.l)};
        int[] stored = {
          t.oop.get(n.row, 0), t.oop.get(n.row, 1), t.oop.get(n.row, 2), t.oop.get(n.row, 3)
        };
        assertArrayEquals(
            n.row == 38 || n.row == 66 ? new int[] {0, type, 0, 0} : actual, stored, n.smiles);
        check(t, m, n.center, n.i, n.j, n.l, expected, name + " " + n.smiles);
      }
      for (String smiles : AROMATICS) {
        var m = molecule(smiles);
        check(t, m, 3, 2, 9, 4, .035, name + " " + smiles);
        check(t, m, 5, 14, 6, 4, .006, name + " " + smiles);
      }
    }
  }
}
