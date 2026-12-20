import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Double.parseDouble;
import static java.lang.Integer.parseInt;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.forcefield.mmff.MMFFMolecule;
import com.actelion.research.chem.forcefield.mmff.Search;
import com.actelion.research.chem.forcefield.mmff.Searchable;
import com.actelion.research.chem.forcefield.mmff.Tables;
import com.actelion.research.chem.forcefield.mmff.VanDerWaals;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffPanelTest {
  private static final Path ROOT =
      Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94");

  // Read the source rows independently of the packaged CSV reader and its search code.
  private static List<String[]> checkIndex(
      String name, int count, Searchable table, int... columns) throws IOException {
    var lines = Files.readAllLines(ROOT.resolve(name + ".csv"));
    assertEquals(count, parseInt(lines.get(0)), name);
    assertEquals(count + 2, lines.size(), name);
    assertEquals(count, table.length(), name);
    var rows = new ArrayList<String[]>();
    int[] previous = null;
    for (int i = 0; i < count; i++) {
      String[] row = lines.get(i + 2).split(",", -1);
      int[] key = new int[columns.length];
      for (int j = 0; j < columns.length; j++) {
        key[j] = parseInt(row[columns[j]]);
        assertEquals(key[j], table.get(i, columns[j]), name);
      }
      if (previous != null) assertTrue(Arrays.compare(previous, key) < 0, name);
      assertEquals(i, Search.binary(columns, key, table), name);
      rows.add(row);
      previous = key;
    }
    return rows;
  }

  @Test
  void atomPropertiesAndFourthRoots() throws IOException {
    var t = Tables.newMMFF94(MMFF94);
    var atoms = checkIndex("atom", 95, t.atom, 0);
    var vdws = checkIndex("vanderwaals", 95, t.vdws, 0);
    for (int i = 0; i < atoms.size(); i++) {
      String[] a = atoms.get(i), v = vdws.get(i);
      assertEquals(a[0], v[0]);
      int type = parseInt(a[0]);
      assertEquals(parseInt(a[1]), t.atom.aspec(type));
      assertEquals(parseInt(a[2]), t.atom.crd(type));
      assertEquals(parseInt(a[3]), t.atom.val(type));
      assertEquals(parseInt(a[4]), t.atom.pilp(type));
      assertEquals(parseInt(a[5]), t.atom.mltb(type));
      assertEquals(a[6].equals("1"), t.atom.arom(type));
      assertEquals(a[7].equals("1"), t.atom.linear(type));
      assertEquals(a[8].equals("1"), t.atom.sbmb(type));
      double alpha = parseDouble(v[1]), scale = parseDouble(v[3]);
      assertEquals(alpha, t.vdws.alpha_i(type));
      assertEquals(parseDouble(v[2]), t.vdws.n_i(type));
      assertEquals(scale, t.vdws.a_i(type));
      assertEquals(parseDouble(v[4]), t.vdws.g_i(type));
      assertEquals(v[5], "'" + t.vdws.da(type) + "'");
      double radius = scale * Math.sqrt(Math.sqrt(alpha));
      assertEquals(radius, t.vdws.r_star(type), 4 * Math.ulp(radius));
    }
    for (int absent : new int[] {0, 83, 84, 85, 86, 100}) {
      assertEquals(-1, Search.binary(0, absent, t.atom));
      assertEquals(-1, Search.binary(0, absent, t.vdws));
    }
  }

  private record BondKey(int left, int right, int code) {}

  @Test
  void exhaustiveBondKeys() throws IOException {
    var t = Tables.newMMFF94(MMFF94);
    var rows = checkIndex("bond", 493, t.bond, 1, 2, 0);
    var index = new HashMap<BondKey, Integer>();
    for (int i = 0; i < rows.size(); i++) {
      var row = rows.get(i);
      var key = new BondKey(parseInt(row[1]), parseInt(row[2]), parseInt(row[0]));
      assertTrue(key.left <= key.right);
      assertNull(index.put(key, i));
      assertEquals(parseDouble(row[3]), t.bond.kb(i));
      assertEquals(parseDouble(row[4]), t.bond.r0(i));
    }
    int hits = 0;
    for (int left = 1; left <= 99; left++) {
      for (int right = left; right <= 99; right++) {
        for (int code = 0; code <= 1; code++) {
          var key = new BondKey(left, right, code);
          int expected = index.getOrDefault(key, -1);
          int actual = Search.binary(new int[] {1, 2, 0}, new int[] {left, right, code}, t.bond);
          assertEquals(expected, actual, key::toString);
          if (actual >= 0) hits++;
        }
      }
    }
    assertEquals(493, hits);
    assertEquals(-1, Search.binary(new int[] {1, 2, 0}, new int[] {1, 1}, t.bond));
  }

  @Test
  void fallbackParametersAndAngles() throws IOException {
    var t = Tables.newMMFF94(MMFF94);
    var defaults = checkIndex("bndk", 58, t.bndk, 0, 1);
    for (int i = 0; i < defaults.size(); i++) {
      assertEquals(parseDouble(defaults.get(i)[2]), t.bndk.r0(i));
      assertEquals(parseDouble(defaults.get(i)[3]), t.bndk.kb(i));
    }
    var radii = checkIndex("covrad", 18, t.covrad, 0);
    for (int i = 0; i < radii.size(); i++) {
      assertEquals(parseDouble(radii.get(i)[1]), t.covrad.r0(i));
      assertEquals(parseDouble(radii.get(i)[2]), t.covrad.chi(i));
    }
    var badger = checkIndex("herschbachlaurie", 25, t.hblaurie, 0, 1);
    for (int i = 0; i < badger.size(); i++)
      for (int j = 2; j <= 4; j++)
        assertEquals(parseDouble(badger.get(i)[j]), t.hblaurie.fget(i, j));
    var angles = checkIndex("angle", 2342, t.angle, 2, 1, 3, 0);
    for (int i = 0; i < angles.size(); i++) {
      assertEquals(parseDouble(angles.get(i)[4]), t.angle.ka(i));
      assertEquals(parseDouble(angles.get(i)[5]), t.angle.theta(i));
    }
    checkIndex("stbn", 282, t.stbn, 2, 1, 3, 0);
  }

  @Test
  void torsionAndOutOfPlaneVariants() throws IOException {
    for (var variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      String dir = variant.equals(MMFF94) ? "" : "94s/";
      boolean plus = variant.equals(MMFF94SPLUS);
      var oop = checkIndex(dir + "outofplane", 117, t.oop, 1, 0, 2, 3);
      for (int i = 0; i < oop.size(); i++)
        assertEquals(parseDouble(oop.get(i)[4]), t.oop.getKoop(i));
      var rows = checkIndex(dir + (plus ? "torsionPlus" : "torsion"),
          plus ? 930 : 926, t.torsion, 2, 3, 1, 4, 0);
      for (int i = 0; i < rows.size(); i++) {
        var row = rows.get(i);
        int a = parseInt(row[1]), b = parseInt(row[2]), c = parseInt(row[3]), d = parseInt(row[4]);
        assertEquals(i, t.torsion.index(a, b, c, d, parseInt(row[0])));
        assertEquals(-1, t.torsion.index(a, b, c, d, 3));
        var k = t.torsion.get(i);
        assertEquals(parseDouble(row[5]), k.v1);
        assertEquals(parseDouble(row[6]), k.v2);
        assertEquals(parseDouble(row[7]), k.v3);
      }
    }
  }

  @Test
  void waterPairAtBufferedRadius() throws Exception {
    var source = Runner.parse("O.O");
    ConformerGenerator.addHydrogenAtoms(source);
    source.ensureHelperArrays(Molecule.cHelperCIP);
    var m = new MMFFMolecule(source);
    var t = Tables.newMMFF94(MMFF94);
    assertEquals(6, m.getAllAtoms());
    // Index by number of hydrogen endpoints. Decimal derivation in docs/mmff-panel.md.
    double[] radius = {3.7568980897709384, 2.548278637753019, 2.613798504611609};
    double[] depth = {0.07625459795691678, 0.018297863420582958, 0.021574173607307295};
    int[] counts = new int[3];
    for (int i = 0; i < 6; i++) {
      boolean hydrogen = m.getAtomicNo(i) == 1;
      assertEquals(hydrogen ? 31 : 70, m.getAtomType(i));
      int parent = hydrogen ? m.getConnAtom(i, 0) : i;
      for (int j = 0; j < 6; j++) {
        boolean otherHydrogen = m.getAtomicNo(j) == 1;
        if (parent == (otherHydrogen ? m.getConnAtom(j, 0) : j)) continue;
        int n = (hydrogen ? 1 : 0) + (otherHydrogen ? 1 : 0);
        counts[n]++;
        var pair = new VanDerWaals(t, m, i, j);
        assertEquals(radius[n], pair.rstar_ij, 1e-13);
        assertEquals(depth[n], pair.well_depth, 1e-14);
        double[] pos = new double[18];
        pos[3 * j] = radius[n];
        assertEquals(-depth[n], pair.getEnergy(pos), 1e-14);
        assertEquals(n == 0 ? -depth[n] : 0.0, pair.getEnergy(pos, null, null, true), 1e-14);

        // At r = R*, the energy equals -epsilon but the radial slope is nonzero.
        double slope = 7 * depth[n] * (1 / 1.07 - 1 / 1.12) / radius[n];
        double[] expected = new double[18], gradient = new double[18];
        expected[3 * i] = -slope;
        expected[3 * j] = slope;
        pair.getGradient(pos, gradient);
        assertArrayEquals(expected, gradient, 1e-14);
      }
    }
    assertArrayEquals(new int[] {2, 8, 8}, counts);
  }
}
