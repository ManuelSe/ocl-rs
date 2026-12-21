import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Double.parseDouble;
import static java.lang.Integer.parseInt;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.MMFFMolecule;
import com.actelion.research.chem.forcefield.mmff.PeriodicTable;
import com.actelion.research.chem.forcefield.mmff.Search;
import com.actelion.research.chem.forcefield.mmff.StretchBend;
import com.actelion.research.chem.forcefield.mmff.Tables;
import com.actelion.research.chem.forcefield.mmff.table.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffDefaultsAuditTest {
  private static final String DATA = "/resources/forcefield/mmff94/";

  private static List<String[]> csv(String name, int count) throws IOException {
    var lines =
        Files.readAllLines(
            Path.of("../../upstream/openchemlib/src/main/resources" + DATA + name + ".csv"));
    assertEquals(count, parseInt(lines.get(0)));
    assertEquals(count + 2, lines.size());
    return lines.stream().skip(2).map(line -> line.split(",", -1)).toList();
  }

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    assertNotNull(m, smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  @Test
  void equivalenceRows() throws IOException {
    var source = csv("def", 99);
    var t = Tables.newMMFF94(MMFF94);
    var d = new Def(t, DATA + "def.csv");
    assertEquals(99, d.table.length);
    for (int type = 1; type <= 99; type++) {
      var expected = Arrays.stream(source.get(type - 1)).mapToInt(Integer::parseInt).toArray();
      assertEquals(5, expected.length);
      assertEquals(type, expected[0]);
      assertEquals(type >= 83 && type <= 86 ? 0 : type, expected[1]);
      for (int x : expected) assertTrue(x >= 0 && x <= 99);
      assertArrayEquals(expected, d.table[type - 1]);
      assertArrayEquals(expected, t.def.table[type - 1]);
      assertNotSame(t.def.table[type - 1], d.table[type - 1]);
    }
  }

  private record Pair(int left, int right) {}

  private static Map<Pair, Integer> keys(List<String[]> rows) {
    var index = new HashMap<Pair, Integer>();
    for (int i = 0; i < rows.size(); i++) {
      var row = rows.get(i);
      int l = parseInt(row[0]), r = parseInt(row[1]);
      assertTrue(l <= r);
      assertNull(index.put(new Pair(l, r), i));
    }
    return index;
  }

  @Test
  void orderedElementAndPeriodKeys() throws IOException {
    var t = Tables.newMMFF94(MMFF94);
    var cov = new CovRad(t, DATA + "covrad.csv");
    var bk = new Bndk(t, DATA + "bndk.csv");
    var hl = new HerschbachLaurie(t, DATA + "herschbachlaurie.csv");
    var radii = csv("covrad", 18);
    var defaults = keys(csv("bndk", 58));
    var badger = keys(csv("herschbachlaurie", 25));
    assertEquals(radii.size(), cov.length());
    assertEquals(defaults.size(), bk.length());
    assertEquals(badger.size(), hl.length());
    var elements = new HashMap<Integer, Integer>();
    for (int i = 0; i < radii.size(); i++) {
      int z = parseInt(radii.get(i)[0]);
      assertEquals(z, cov.get(i, 0));
      assertNull(elements.put(z, i));
    }
    defaults.forEach((key, row) -> assertEquals(key, new Pair(bk.get(row, 0), bk.get(row, 1))));
    badger.forEach((key, row) -> assertEquals(key, new Pair(hl.get(row, 0), hl.get(row, 1))));
    int found = 0, hitB = 0, hitH = 0;
    for (int l = 0; l <= 54; l++) {
      int idx = Search.binary(0, l, cov);
      assertEquals(elements.getOrDefault(l, -1), idx);
      if (idx >= 0) found++;
      for (int r = 0; r <= 54; r++) {
        int bi = Search.binary(new int[] {0, 1}, new int[] {l, r}, bk);
        int hi = Search.binary(new int[] {0, 1}, new int[] {l, r}, hl);
        assertEquals(defaults.getOrDefault(new Pair(l, r), -1), bi);
        assertEquals(badger.getOrDefault(new Pair(l, r), -1), hi);
        if (bi >= 0) hitB++;
        if (hi >= 0) hitH++;
      }
    }
    assertEquals(18, found);
    assertEquals(58, hitB);
    assertEquals(25, hitH);
  }

  private record BondCase(String smiles, double kb, double r0) {}

  // Independent MMFF94 comparison with RDKit 2025.09.3.
  @Test
  void empiricalBonds() throws Exception {
    var t = Tables.newMMFF94(MMFF94);
    var bond = new Bond(t, DATA + "bond.csv");
    assertEquals(493, bond.length());
    var source = csv("bond", 493);
    for (int i = 0; i < source.size(); i++)
      for (int c = 0; c < 3; c++) assertEquals(parseInt(source.get(i)[c]), bond.get(i, c));
    var probes =
        List.of(
            new BondCase("CC", 4.258, 1.508),
            new BondCase("ClCl", 3.1994717960125834, 2.02),
            new BondCase("BrBr", 2.2774733702350343, 2.3),
            new BondCase("II", 1.636431124434056, 2.66),
            new BondCase("[SiH3][SiH3]", 1.3693177744100367, 2.3),
            new BondCase("[SiH3]P", 1.6137460634840104, 2.2227563620660233),
            new BondCase("[SiH3]Br", 1.9617406909137158, 2.215),
            new BondCase("[SiH3]I", 1.461977081327209, 2.4504637111311722),
            new BondCase("FF", 6.139536607422718, 1.48),
            new BondCase("FCl", 7.480465917592369, 1.6285927784776462),
            new BondCase("FBr", 4.642386193457866, 1.7565711795729944),
            new BondCase("FI", 7.6089498922466134, 1.859687231739248),
            new BondCase("ClBr", 3.8440630898674333, 2.1570801641341424),
            new BondCase("ClI", 2.499375186808644, 2.2964721425110266),
            new BondCase("BrI", 1.7863119097674447, 2.445053382772597));
    int direct = 0, element = 0, period = 0;
    for (var q : probes) {
      var m = molecule(q.smiles);
      int a = m.getAtomType(0), b = m.getAtomType(1);
      int x = m.getAtomicNo(0), y = m.getAtomicNo(1);
      if (Search.binary(new int[] {1, 2, 0}, new int[] {Math.min(a, b), Math.max(a, b), 0}, bond)
          >= 0) direct++;
      else if (Search.binary(new int[] {0, 1}, new int[] {Math.min(x, y), Math.max(x, y)}, t.bndk)
          >= 0) element++;
      else period++;
      for (int i = 0; i < 2; i++) {
        assertEquals(q.kb, bond.kb(m, i, 1 - i), 8 * Math.ulp(q.kb), q.smiles);
        assertEquals(q.r0, bond.r0(m, i, 1 - i), 4 * Math.ulp(q.r0), q.smiles);
      }
    }
    assertEquals(1, direct);
    assertEquals(7, element);
    assertEquals(7, period);
  }

  private static final String[] ENDS = {"", "C", "Cl", "Br", "I"};
  private static final int[] TYPES = {5, 1, 12, 13, 14};
  private static final int[] Z = {1, 6, 17, 35, 53};

  private record Triple(int center, int left, int right) {}

  private static Map<Triple, Integer> zeroCode(List<String[]> rows) {
    var map = new HashMap<Triple, Integer>();
    for (int i = 0; i < rows.size(); i++) {
      var r = rows.get(i);
      if (parseInt(r[0]) == 0)
        assertNull(map.put(new Triple(parseInt(r[2]), parseInt(r[1]), parseInt(r[3])), i));
    }
    return map;
  }

  @Test
  void allStretchBendDefaults() throws Exception {
    var rows = csv("dfsb", 30);
    var explicit = csv("stbn", 282);
    var byType = zeroCode(explicit);
    var angles = zeroCode(csv("angle", 2342));
    var t = Tables.newMMFF94(MMFF94);
    var d = new Dfsb(t, DATA + "dfsb.csv");
    var s = new Stbn(t, DATA + "stbn.csv");
    assertEquals(30, d.length());
    assertEquals(282, s.length());
    for (int i = 0; i < explicit.size(); i++)
      for (int c = 0; c < 4; c++) assertEquals(parseInt(explicit.get(i)[c]), s.get(i, c));
    int index = 0, primary = 0, wildcard = 0;
    for (int j = 1; j <= 2; j++)
      for (int i = 0; i < 5; i++)
        for (int k = i; k < 5; k++) {
          String[] row = rows.get(index);
          assertEquals(
              List.of(i, j, k), List.of(d.get(index, 0), d.get(index, 1), d.get(index, 2)));
          assertEquals(
              List.of(i, j, k), List.of(parseInt(row[0]), parseInt(row[1]), parseInt(row[2])));
          int hydrogens = 2 + (i == 0 ? 1 : 0) + (k == 0 ? 1 : 0);
          String smiles = ENDS[i] + (j == 1 ? "C" : "[SiH" + hydrogens + "]") + ENDS[k];
          var m = molecule(smiles);
          int center = i == 0 ? 0 : 1;
          int left = i == 0 ? m.getAtoms() : 0;
          int right = k == 0 ? left + 1 : center + 1;
          int centralType = j == 1 ? 1 : 19;
          assertEquals(centralType, m.getAtomType(center), smiles);
          assertEquals(Z[i], m.getAtomicNo(left), smiles);
          assertEquals(Z[k], m.getAtomicNo(right), smiles);
          assertEquals(TYPES[i], m.getAtomType(left), smiles);
          assertEquals(TYPES[k], m.getAtomType(right), smiles);
          int lo = Math.min(TYPES[i], TYPES[k]), hi = Math.max(TYPES[i], TYPES[k]);
          var key = new Triple(centralType, lo, hi);
          int st = byType.getOrDefault(key, -1);
          if (st >= 0) primary++;
          int angle = angles.getOrDefault(key, -1);
          if (angle < 0) {
            wildcard++;
            angle = angles.get(new Triple(centralType, 0, 0));
          }
          for (int direction = 0; direction < 2; direction++) {
            int a = direction == 0 ? left : right, b = direction == 0 ? right : left;
            assertTrue(StretchBend.valid(t, m, a, center, b), smiles);
            assertEquals(index, d.index(m, a, center, b), smiles);
            double coeff = parseDouble(row[3 + direction]);
            assertEquals(coeff, d.kb(m, a, center, b), smiles);
            assertEquals(st, s.index(m, a, center, b), smiles);
            assertEquals(angle, t.angle.index(m, a, center, b), smiles);
            if (st >= 0) {
              int side = m.getAtomType(a) > m.getAtomType(b) ? 5 : 4;
              coeff = parseDouble(explicit.get(st)[side]);
            }
            assertEquals(coeff, s.kba(m, a, center, b), smiles);
            assertEquals(coeff, t.stbn.kba(m, a, center, b), smiles);
          }
          index++;
        }
    assertEquals(30, index);
    assertEquals(6, primary);
    assertEquals(13, wildcard);
  }

  @Test
  void periodOrderAndMissingKeys() throws Exception {
    for (int i = 0; i < Z.length; i++) {
      assertEquals(i, PeriodicTable.row(Z[i]));
      assertEquals(i == 0 ? 0 : i + 1, PeriodicTable.rowtm(Z[i]));
    }
    for (int z : new int[] {21, 29, 30, 39, 47, 48})
      assertEquals(z < 39 ? 40 : 50, PeriodicTable.rowtm(z));
    var rows = csv("dfsb", 30);
    var d = Tables.newMMFF94(MMFF94).dfsb;
    var map = new HashMap<Triple, Integer>();
    for (int n = 0; n < rows.size(); n++) {
      var r = rows.get(n);
      assertNull(map.put(new Triple(parseInt(r[1]), parseInt(r[0]), parseInt(r[2])), n));
    }
    int misses = 0;
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        for (int k = 0; k < 5; k++) {
          int expected = map.getOrDefault(new Triple(j, i, k), -1);
          assertEquals(expected, Search.binary(new int[] {1, 0, 2}, new int[] {j, i, k}, d));
          if (expected < 0) misses++;
        }
    assertEquals(95, misses);
    // Negative table probe only. Using the bromine as center cannot form a real angle.
    var m = molecule("CBr");
    assertFalse(StretchBend.valid(Tables.newMMFF94(MMFF94), m, 0, 1, 2));
    assertEquals(-1, d.index(m, 0, 1, 2));
    assertEquals(0, d.kb(m, 0, 1, 2));
  }

  private record Stretch(String smiles, double rH, double rX, double theta, double kH, double kX) {}

  @Test
  void isolatedStretchBendEnergy() throws Exception {
    var examples =
        List.of(
            new Stretch("CBr", 1.093, 1.949, 106.049, .05, .35),
            new Stretch("[SiH3]Cl", 1.485, 2.05, 106.756, 0, .15),
            new Stretch("CC", 1.093, 1.508, 110.549, .07, .227),
            new Stretch("CCl", 1.093, 1.773, 108.162, -.018, .38));
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      assertTrue(StretchBend.findIn(t, molecule("[SiH4]")).isEmpty());
      for (var q : examples) {
        var m = molecule(q.smiles);
        int h = m.getAtoms();
        assertEquals(1, m.getAtomicNo(h));
        assertEquals(0, m.getConnAtom(h, 0));
        var forward = new StretchBend(t, m, h, 0, 1);
        var reverse = new StretchBend(t, m, 1, 0, h);
        assertEquals(q.kH, forward.kba_ijk);
        assertEquals(q.kX, forward.kba_kji);
        assertEquals(q.kX, reverse.kba_ijk);
        assertEquals(q.kH, reverse.kba_kji);
        assertEquals(q.rH, forward.r0i);
        assertEquals(q.rX, forward.r0k);
        assertEquals(q.theta, forward.theta0);
        for (double dh : new double[] {-.1, 0, .1})
          for (double dx : new double[] {-.1, 0, .1}) {
            // Right angle at atom 0. Each coordinate changes only one bond length.
            double[] p = new double[3 * m.getAllAtoms()];
            p[h * 3] = q.rH + dh;
            p[4] = q.rX + dx;
            double expected = 143.9325 * Math.toRadians(90 - q.theta) * (q.kH * dh + q.kX * dx);
            assertEquals(expected, forward.getEnergy(p), 3e-14, q.smiles);
            assertEquals(expected, reverse.getEnergy(p), 3e-14, q.smiles);
          }
      }
    }
  }
}
