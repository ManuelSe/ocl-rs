import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.MMFFMolecule;
import com.actelion.research.chem.forcefield.mmff.Search;
import com.actelion.research.chem.forcefield.mmff.Tables;
import com.actelion.research.chem.forcefield.mmff.table.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffMolecularLookupTest {
  // CO2 atom typing changed in upstream PR 186 (2f606893).
  private static final boolean PIN = true;
  private static final String ROOT = "/resources/forcefield/mmff94/";

  // SMILES, zero-based indices, three MMFF types, angle class, row, raw k, effective k, degrees.
  // Independent RDKit 2025.09.3 calculations plus direct angle.csv keys, see
  // docs/mmff-molecular-lookups.md.
  private static final String PANEL =
      """
      O 102 31 70 31 0 2235 0.658 0.658 103.978
      N 102 23 8 23 0 849 0.595 0.595 105.998
      [NH4+] 102 36 34 36 0 1521 0.578 0.578 107.787
      C 102 5 1 5 0 106 0.516 0.516 108.836
      C#N 201 5 4 42 0 708 0.0 0.3050860018851489 180.0
      CC#N 012 1 4 42 0 711 0.463 0.463 180.0
      N#CC#N 012 42 4 4 1 709 0.0 0.4335999682627351 180.0
      O=C=N 012 7 4 9 0 722 0.648 0.648 180.0
      C=C=C 012 2 4 2 0 712 0.442 0.442 180.0
      C=C 201 5 2 2 0 321 0.535 0.535 121.004
      O=S=O 012 32 74 32 0 2241 0.0 1.571476142971635 113.0
      O=S(=O)(O)O 012 32 18 32 0 1110 1.569 1.569 120.924
      [O-]S(=O)(=O)[O-] 012 32 18 32 0 1110 1.569 1.569 120.924
      [O-][N+](=O)O 012 32 45 32 0 1843 1.467 1.467 128.036
      C[N+](=O)[O-] 012 1 45 32 0 1834 1.26 1.26 118.182
      [O-]C(=O)C 012 32 41 32 0 1773 1.181 1.181 130.6
      O=P(O)(O)O 012 32 25 6 0 1400 1.501 1.501 109.688
      [O-]P(=O)([O-])[O-] 012 32 25 32 0 1428 1.248 1.248 122.857
      OP(O)O 012 6 26 6 0 1456 1.833 1.833 97.935
      O=CO 012 7 3 6 0 571 1.155 1.155 124.425
      NC=O 012 10 3 7 0 593 0.907 0.907 127.152
      N=C=N 012 9 4 9 0 708 0.0 0.5648503979484896 180.0
      N=C(N)N 012 9 3 40 0 628 0.844 0.844 128.078
      N#CS 012 42 4 15 0 724 0.487 0.487 180.0
      COC 012 1 6 1 0 734 1.197 1.197 106.926
      c1ccccc1 012 37 37 37 0 1586 0.669 0.669 119.977
      c1ncccc1 012 37 38 37 0 1639 1.085 1.085 115.406
      c1occc1 012 63 59 63 0 1958 1.273 1.273 106.313
      c1sccc1 012 63 44 63 0 1826 1.962 1.962 88.495
      c1[nH]ccc1 012 63 39 63 0 1674 1.152 1.152 109.599
      c1[nH+]cccc1 012 37 58 37 0 1953 0.996 0.996 122.71
      c1ccccc1-c1ccccc1 456 37 37 37 1 1587 0.864 0.864 122.227
      C=C-C=C 012 2 2 2 1 313 0.747 0.747 121.55
      F/C=C/F 012 11 2 2 0 329 1.089 1.089 119.1
      FC(F)F 012 11 1 11 0 203 1.638 1.638 106.081
      FC#CF 012 11 4 4 0 708 0.0 0.4998329097861124 180.0
      N=[N+]=[N-] 012 9 53 47 0 1866 0.649 0.649 180.0
      C[N+](C)(C)C 012 1 34 1 0 1505 0.862 0.862 112.251
      O=[N+]([O-])[O-] 012 32 45 32 0 1843 1.467 1.467 128.036
      F[P](F)F 012 11 26 11 0 1462 1.757 1.757 94.795
      O=S(C)C 012 7 17 1 0 1050 1.408 1.408 107.104
      S=C=S 012 72 4 72 0 708 0.0 0.44479670566911317 180.0
      C#CC#C 012 4 4 4 1 709 0.0 0.3965519119155142 180.0
      C=C1CC1 012 2 2 22 0 342 0.809 0.809 126.82
      C1=CC1 012 2 2 22 3 343 0.149 0.149 66.165
      C1=CCC1 012 30 30 20 4 1495 1.117 1.117 95.513
      C1=CC=C1 012 30 30 30 7 1474 0.0 1.3047629683927138 92.3
      """;

  @Test
  void molecularAngles() {
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      var angles = t.angle;
      assertEquals(2342, angles.length());
      int[] kinds = new int[9];
      int empirical = 0;
      for (String line : PANEL.lines().toList()) {
        var f = line.split(" ");
        var m = new SmilesParser().parseMolecule(f[0]);
        ConformerGenerator.addHydrogenAtoms(m);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        var mm = new MMFFMolecule(m);
        int[] sites = f[1].chars().map(ch -> ch - '0').toArray();
        assertEquals(3, sites.length);
        for (int i = 0; i < 3; i++)
          assertEquals(Integer.parseInt(f[i + 2]), mm.getAtomType(sites[i]), line);
        int kind = Integer.parseInt(f[5]), row = Integer.parseInt(f[6]);
        kinds[kind]++;
        assertEquals(kind, angles.get(row, 0), line);
        assertEquals(Integer.parseInt(f[3]), angles.get(row, 2), line);
        double raw = Double.parseDouble(f[7]),
            k = Double.parseDouble(f[8]),
            theta = Double.parseDouble(f[9]);
        assertEquals(raw, angles.ka(row));
        if (raw == 0) {
          empirical++;
          assertTrue(k > 0);
        } else assertEquals(raw, k);
        for (int order : new int[] {0, 2}) {
          int a = sites[order], b = sites[1], c = sites[2 - order];
          assertEquals(row, angles.index(mm, a, b, c), line);
          assertEquals(theta, angles.theta(mm, a, b, c), line);
          assertEquals(k, angles.ka(mm, a, b, c), 1e-12, line);
        }
      }
      assertArrayEquals(new int[] {40, 4, 0, 1, 1, 0, 0, 1, 0}, kinds);
      assertEquals(8, empirical);
    }
  }

  @Test
  void carbonDioxideTyping() {
    var source = new SmilesParser().parseMolecule("O=C=O");
    source.ensureHelperArrays(Molecule.cHelperCIP);
    var m = new MMFFMolecule(source);
    int oxygen = PIN ? 32 : 7;
    // Pin uses the covalent-radius fallback. The corrected type pair 4/7 has a direct row.
    double distance = PIN ? .77 + .72 - .085 : 1.176;
    double k = 1.75 * 3.045 * 3.045 * 1.016 / (2 * distance * Math.PI * Math.PI);
    assertEquals(4, m.getAtomType(1));
    assertEquals(oxygen, m.getAtomType(0));
    assertEquals(oxygen, m.getAtomType(2));
    var formal = com.actelion.research.chem.forcefield.mmff.type.Charge.getFormalCharges(m);
    assertArrayEquals(PIN ? new double[] {-.5, 0, -.5} : new double[3], formal, 1e-12);
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      for (int a : new int[] {0, 2}) {
        assertEquals(distance, t.bond.r0(m, a, 1), 1e-12);
        assertEquals(708, t.angle.index(m, a, 1, 2 - a));
        assertEquals(180, t.angle.theta(m, a, 1, 2 - a));
        assertEquals(k, t.angle.ka(m, a, 1, 2 - a), 1e-12);
      }
    }
  }

  @Test
  void independentResourcePaths() {
    // Cross two variant choices to detect accidental coupling between constructor arguments.
    for (boolean staticPlane : new boolean[] {true, false}) {
      String plane = ROOT + (staticPlane ? "94s/" : "") + "outofplane.csv";
      String torsion = ROOT + (staticPlane ? "" : "94s/") + "torsion.csv";
      var t =
          new Tables(
              ROOT + "angle.csv",
              ROOT + "atom.csv",
              ROOT + "bci.csv",
              ROOT + "bndk.csv",
              ROOT + "bond.csv",
              ROOT + "covrad.csv",
              ROOT + "dfsb.csv",
              ROOT + "def.csv",
              ROOT + "herschbachlaurie.csv",
              plane,
              ROOT + "pbci.csv",
              ROOT + "stbn.csv",
              torsion,
              ROOT + "vanderwaals.csv");
      var oop = new OutOfPlane(t, plane);
      assertEquals(117, oop.length());
      assertArrayEquals(
          new int[] {0, 10, 0, 0},
          new int[] {oop.get(38, 0), oop.get(38, 1), oop.get(38, 2), oop.get(38, 3)});
      double expectedPlane = staticPlane ? .015 : -.020;
      assertEquals(expectedPlane, oop.getKoop(38));
      assertEquals(expectedPlane, t.oop.getKoop(38));
      int row = t.torsion.index(5, 1, 1, 10, 0);
      assertEquals(22, row);
      var coefficients = t.torsion.new Kb(row);
      assertEquals(0, coefficients.v1);
      assertEquals(0, coefficients.v2);
      double expectedThird = staticPlane ? .427 : .418;
      assertEquals(expectedThird, coefficients.v3);
      coefficients.v3 = -1;
      assertEquals(expectedThird, t.torsion.get(row).v3);
      assertEquals(expectedThird, t.torsion.new Kb(0, 0, expectedThird).v3);
      assertEquals(0, t.torsion.new Kb().v3);
      assertEquals(expectedPlane, oop.getKoop(38));
    }
  }

  @Test
  void compressedTypeIds() {
    var t = Tables.newMMFF94(MMFF94);
    var vdw = new VanDerWaals(t, ROOT + "vanderwaals.csv");
    var charge = new Charge(t, ROOT + "pbci.csv", ROOT + "bci.csv");
    assertEquals(95, vdw.length());
    assertEquals(95, t.atom.length());
    for (int i = 0; i < 95; i++) {
      int type = i < 82 ? i + 1 : i + 5;
      assertEquals(type, t.atom.get(i, 0));
      assertEquals(type, vdw.get(i, 0));
      assertEquals(i, Search.binary(0, type, vdw));
      assertEquals(t.atom.get(i, 1), t.atom.aspec(type));
    }
    for (int type = 83; type <= 86; type++) assertEquals(-1, Search.binary(0, type, vdw));
    assertEquals(-.135, charge.getPbci(2));
    assertEquals(.1382, charge.getPartial(0, 1, 2));
    assertEquals(-.1382, charge.getPartial(0, 2, 1));
    // No class 1 increment for this pair. Use the polarity difference instead.
    assertEquals(.135, charge.getPartial(1, 1, 2));
    assertEquals(-.135, charge.getPartial(1, 2, 1));
  }
}
