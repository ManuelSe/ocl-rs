import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Torsion;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffTorsionVariantTest {
  // SMILES, path indices, primary torsion class, actual atom types, zero-based
  // CSV rows for MMFF94 / MMFF94s and MMFF94s+ respectively. RDKit 2026.03.4
  // independently verified both standard variants in both directions.
  private static final String PANEL =
      """
      CCNC=O 5 0 1 2 0 5 1 1 10 22 22
      C=CCF 3 2 1 6 0 11 1 2 5 39 39
      C=CCF 3 2 1 0 0 11 1 2 2 42 42
      FCC=C1CCC1 0 1 2 3 0 11 1 2 30 42 42
      C1=CCCC1 3 2 1 0 5 1 1 2 2 43 43
      C=CCC 3 2 1 0 0 1 1 2 2 45 45
      FCC(=O)C1CCC1 0 1 2 4 0 11 1 3 20 67 67
      O=C(CF)C 3 2 1 4 0 11 1 3 1 67 67
      O=CCF 3 2 1 4 0 11 1 3 5 68 68
      O=CCF 3 2 1 0 0 11 1 3 7 69 69
      CCC(=O)N 0 1 2 4 0 1 1 3 10 74 74
      CC(=O)NO 5 0 1 3 0 5 1 3 10 83 83
      O=CCNC=O 3 2 1 0 0 10 1 3 7 92 92
      NC(=O)CNC=O 4 3 1 0 0 10 1 3 10 93 93
      O=CNCF 4 3 2 1 0 11 1 10 3 130 130
      CCNC=O 0 1 2 3 0 1 1 10 3 131 131
      CCN(O)C=O 0 1 2 3 0 1 1 10 6 132 132
      CCNC=O 0 1 2 10 0 1 1 10 28 133 133
      O=CCNC=O 1 2 3 4 0 3 1 10 3 134 134
      O=CCNC=O 1 2 3 9 0 3 1 10 28 135 135
      CN(C)C=O 5 0 1 2 0 5 1 10 1 136 136
      CNC=O 4 0 1 2 0 5 1 10 3 137 137
      CN(O)C=O 5 0 1 2 0 5 1 10 6 138 138
      CNC=O 4 0 1 7 0 5 1 10 28 139 139
      CNC=N 4 0 1 7 0 5 1 40 28 201 201
      CNc1ccccc1 8 0 1 2 0 5 1 40 37 202 202
      C=C(C)C(=O)N 2 1 3 5 1 1 2 3 10 280 280
      C=CC(=O)N 0 1 2 4 1 2 2 3 10 286 286
      C=CC(=O)N 7 1 2 4 1 5 2 3 10 292 292
      C=CN 0 1 2 6 0 2 2 40 28 332 332
      C=CN 5 1 2 6 0 5 2 40 28 333 333
      O=COO 0 1 2 3 0 7 3 6 6 377 377
      COC=O 3 2 1 0 0 7 3 6 1 378 378
      CN=CN 3 2 1 0 0 40 3 9 1 389 389
      NC=N 0 1 2 6 0 40 3 9 27 390 390
      CNC(=O)C 4 2 1 0 0 1 3 10 1 395 395
      CC(=O)NO 0 1 3 4 0 1 3 10 6 396 396
      CC(=O)NO 0 1 3 8 0 1 3 10 28 397 397
      C=CC(=O)N 1 2 4 8 2 2 3 10 28 398 398
      CNC=O 8 2 1 0 0 5 3 10 1 399 399
      O=CNC=O 5 1 2 3 0 5 3 10 3 400 400
      NC=O 5 1 0 3 0 5 3 10 28 401 401
      CNC=O 3 2 1 0 0 7 3 10 1 402 402
      O=CNC=O 0 1 2 3 0 7 3 10 3 403 403
      CC(=O)NO 2 1 3 4 0 7 3 10 6 404 404
      NC=O 2 1 0 3 0 7 3 10 28 405 405
      NC(=O)N 3 1 0 4 0 10 3 10 28 406 406
      FC1(C=O)CCC1 3 2 1 0 0 7 3 20 11 419 419
      O=CC1CCC1 0 1 2 3 0 7 3 20 20 421 421
      O=CC1CC1 0 1 2 3 0 7 3 22 22 428 428
      NC=N 5 1 0 3 0 5 3 40 28 443 443
      NC=N 2 1 0 3 0 9 3 40 28 444 444
      N=C(N)N 3 1 2 5 0 40 3 40 28 445 445
      CN(O)C=O 8 2 1 0 0 21 6 10 1 495 495
      CC(=O)NO 9 4 3 1 0 21 6 10 3 496 496
      CC(=O)Nc1ccccc1 1 3 4 5 0 3 10 37 37 612 612
      CC(=O)Nc1ccco1 1 3 4 5 0 3 10 63 64 618 618
      CC(=O)Nc1cccs1 1 3 4 8 0 3 10 63 44 618 619
      CC(=O)Nc1ccsc1 1 3 4 5 0 3 10 64 64 619 620
      CC(=O)Nc1ccsc1 12 3 4 8 0 28 10 64 63 619 621
      SSc1ccccc1 0 1 2 3 0 15 15 37 37 635 637
      CSc1ccccc1 0 1 2 3 0 1 15 37 37 637 639
      FC1C=CC1 0 1 2 3 0 11 20 30 30 716 718
      C1CC1c1ccccc1 1 2 3 4 0 22 22 37 37 735 737
      c1ccc(-n2cccc2)cc1 2 3 4 5 1 37 37 39 63 792 794
      CNc1ccccc1 3 2 1 0 0 37 37 40 1 795 797
      CNc1ccccc1 3 2 1 11 0 37 37 40 28 796 798
      c1ccc(-c2cccs2)cc1 2 3 4 5 1 37 37 63 64 811 813
      c1ccc(-c2ccc[nH]2)cc1 2 3 4 8 1 37 37 63 39 811 814
      c1ccc(-c2cccs2)cc1 2 3 4 8 1 37 37 63 44 811 815
      """;
  private static final Path ROOT =
      Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94");

  private record Key(int type, int i, int j, int k, int l) {
    boolean oneWildcard() {
      return (i == 0) != (l == 0);
    }

    Key terminals(int i, int l) {
      return new Key(type, i, j, k, l);
    }
  }

  private record Triple(double v1, double v2, double v3) {}

  private record Row(Key key, Triple values) {}

  private record Variant(String name, List<Row> rows, Map<Key, Triple> values, Tables tables) {
    static Variant load(String name, String source, int size) throws IOException {
      var lines = Files.readAllLines(ROOT.resolve(source + ".csv"));
      assertEquals(size, Integer.parseInt(lines.getFirst()));
      assertEquals(size + 2, lines.size());
      var table = new LinkedHashMap<Key, Triple>();
      var rows = new ArrayList<Row>();
      for (String line : lines.subList(2, lines.size())) {
        var x = Arrays.stream(line.split(",")).mapToDouble(Double::parseDouble).toArray();
        var key = new Key((int) x[0], (int) x[1], (int) x[2], (int) x[3], (int) x[4]);
        var value = new Triple(x[5], x[6], x[7]);
        assertNull(table.put(key, value));
        rows.add(new Row(key, value));
      }
      return new Variant(name, rows, table, Tables.newMMFF94(name));
    }
  }

  private record PathAtoms(int i, int j, int k, int l) {
    PathAtoms reverse() {
      return new PathAtoms(l, k, j, i);
    }
  }

  private record Sample(String smiles, PathAtoms path, Key actual, int base, int plus) {
    static Sample parse(String input) {
      var parts = input.split(" ");
      var x = Arrays.stream(parts).skip(1).mapToInt(Integer::parseInt).toArray();
      return new Sample(
          parts[0],
          new PathAtoms(x[0], x[1], x[2], x[3]),
          new Key(x[4], x[5], x[6], x[7], x[8]),
          x[9],
          x[10]);
    }

    MMFFMolecule molecule() throws Exception {
      var m = new SmilesParser().parseMolecule(smiles);
      assertNotNull(m, smiles);
      ConformerGenerator.addHydrogenAtoms(m);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      return new MMFFMolecule(m);
    }
  }

  private static Set<Key> changes(Variant earlier, Variant later) {
    assertTrue(later.values.keySet().containsAll(earlier.values.keySet()));
    var diff = new HashSet<Key>();
    later.values.forEach(
        (key, v) -> {
          if (!v.equals(earlier.values.get(key))) diff.add(key);
        });
    return diff;
  }

  @Test
  void changedRowsAndWildcardPriority() throws Exception {
    var standard = Variant.load(MMFF94, "torsion", 926);
    var stat = Variant.load(MMFF94S, "94s/torsion", 926);
    var plus = Variant.load(MMFF94SPLUS, "94s/torsionPlus", 930);
    var staticChanges = changes(standard, stat);
    var plusChanges = changes(stat, plus);
    assertEquals(42, staticChanges.size());
    assertEquals(11, plusChanges.size());
    assertTrue(Collections.disjoint(staticChanges, plusChanges));
    assertEquals(4, plusChanges.stream().filter(k -> !stat.values.containsKey(k)).count());
    var single = new HashSet<Key>();
    for (var k : plus.values.keySet()) if (k.oneWildcard()) single.add(k);
    assertEquals(10, single.size());
    var partialTypes = new HashMap<Integer, Integer>();
    for (String line : Files.readAllLines(ROOT.resolve("def.csv")).stream().skip(2).toList()) {
      var x = line.split(",");
      partialTypes.put(Integer.parseInt(x[0]), Integer.parseInt(x[2]));
    }
    assertEquals(2, partialTypes.get(30));
    assertEquals(1, partialTypes.get(20));
    var smilesSet = new HashSet<String>();
    for (String line : PANEL.lines().toList()) {
      var s = Sample.parse(line);
      smilesSet.add(s.smiles);
      var m = s.molecule();
      var q = s.actual;
      var p = s.path;
      assertEquals(q.i, m.getAtomType(p.i), line);
      assertEquals(q.j, m.getAtomType(p.j), line);
      assertEquals(q.k, m.getAtomType(p.k), line);
      assertEquals(q.l, m.getAtomType(p.l), line);
      for (var v : List.of(standard, stat, plus)) {
        var selected = v.rows.get(v == plus ? s.plus : s.base);
        // Every probe is already in increasing central type order, with
        // ordered termini when the central types coincide. No competing
        // one-sided entries can apply to the same panel member.
        var specific = q.terminals(partialTypes.get(q.i), 0);
        var alternate = q.terminals(0, partialTypes.get(q.l));
        assertFalse(v.values.containsKey(specific) && v.values.containsKey(alternate), line);
        var matches = List.of(q, specific, alternate, q.terminals(0, 0));
        assertEquals(
            matches.stream().filter(v.values::containsKey).findFirst().orElseThrow(),
            selected.key,
            line);
        if (v == stat) staticChanges.remove(selected.key);
        if (v == plus) {
          plusChanges.remove(selected.key);
          single.remove(selected.key);
        }
        for (var path : List.of(p, p.reverse())) {
          int type = Torsion.getType(v.tables, m, path.i, path.j, path.k, path.l);
          assertEquals(q.type == 5 ? 50 : q.type, type, line);
          var kb = v.tables.torsion.getForceConstants(m, path.i, path.j, path.k, path.l);
          assertEquals(selected.values, new Triple(kb.v1, kb.v2, kb.v3), line);
        }
        var terms = TorsionAngle.findIn(v.tables, m);
        int found = 0;
        for (var term : terms) {
          var atoms = new PathAtoms(term.a1, term.a2, term.a3, term.a4);
          if (atoms.equals(p) || atoms.equals(p.reverse())) {
            found++;
            assertEquals(selected.values, new Triple(term.v1, term.v2, term.v3), line);
          }
        }
        assertEquals(selected.values.equals(new Triple(0, 0, 0)) ? 0 : 1, found, line);
      }
    }
    assertEquals(70, PANEL.lines().count());
    assertEquals(45, smilesSet.size());
    assertTrue(staticChanges.isEmpty());
    assertTrue(plusChanges.isEmpty());
    // For *-20-30-30, the retained terminal must have reduced type 30.
    assertFalse(partialTypes.containsValue(30));
    assertEquals(Set.of(new Key(0, 0, 20, 30, 30)), single);
  }

  @Test
  void harmonicsRecoveredFromEnergyAndTorque() throws Exception {
    var variants =
        List.of(
            Variant.load(MMFF94, "torsion", 926),
            Variant.load(MMFF94S, "94s/torsion", 926),
            Variant.load(MMFF94SPLUS, "94s/torsionPlus", 930));
    for (String line : PANEL.lines().toList()) {
      var s = Sample.parse(line);
      var m = s.molecule();
      for (var v : variants) {
        var expected = v.rows.get(v.name.equals(MMFF94SPLUS) ? s.plus : s.base).values;
        for (var path : List.of(s.path, s.path.reverse())) {
          var term = new TorsionAngle(v.tables, m, path.i, path.j, path.k, path.l);
          recover(term, s.path, 3 * m.getAllAtoms(), expected, v.name + " " + line);
        }
      }
    }
  }

  private static void recover(
      TorsionAngle term, PathAtoms path, int size, Triple target, String label) {
    // Orthogonal unit vectors along the axis, the initial radius, and
    // the tangent are (.6,.8,0), (0,0,1), (.8,-.6,0), respectively.
    int samples = 16, end = 3 * path.l;
    double[] pos = new double[size];
    pos[3 * path.i + 2] = 1;
    pos[3 * path.k] = .9;
    pos[3 * path.k + 1] = 1.2;
    double[] cosine = new double[4], sine = new double[4];
    for (int j = 0; j < samples; j++) {
      double angle = 2 * Math.PI * (j + .5) / samples;
      double s = Math.sin(angle), c = Math.cos(angle);
      pos[end] = .9 + .8 * s;
      pos[end + 1] = 1.2 - .6 * s;
      pos[end + 2] = c;
      double energy = term.getEnergy(pos);
      var grad = new double[size];
      term.getGradient(pos, grad);
      double derivative = .8 * c * grad[end] - .6 * c * grad[end + 1] - s * grad[end + 2];
      for (int h = 0; h <= 3; h++) {
        cosine[h] += energy * Math.cos(h * angle);
        sine[h] += derivative * Math.sin(h * angle);
      }
    }
    double[] expected = {0, target.v1, target.v2, target.v3};
    assertEquals((target.v1 + target.v2 + target.v3) / 2, cosine[0] / samples, 2e-13, label);
    for (int h = 1; h <= 3; h++) {
      double scale = (h == 2 ? -4. : 4.) / samples;
      assertEquals(expected[h], scale * cosine[h], 2e-13, label);
      assertEquals(expected[h], -scale * sine[h] / h, 3e-13, label);
    }
  }
}
