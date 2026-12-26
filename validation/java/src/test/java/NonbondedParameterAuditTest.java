import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInstance;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

@TestInstance(TestInstance.Lifecycle.PER_CLASS)
class NonbondedParameterAuditTest {
  // Input order, then explicit hydrogens by parent. Independently typed with
  // RDKit 2025.09.3, both MMFF94 and MMFF94s. See docs/nonbonded-parameters.md.
  private static final String CASES = """
      C 1 5 5 5 5
      C=C 2 2 5 5 5 5
      C=O 3 7 5 5
      C#C 4 4 5 5
      CO 1 6 5 5 5 21
      N 8 23 23 23
      C=N 3 9 5 5 27
      NC=O 10 3 7 28 28 5
      CF 1 11 5 5 5
      CCl 1 12 5 5 5
      CBr 1 13 5 5 5
      CI 1 14 5 5 5
      CS 1 15 5 5 5 71
      C=S 3 16 5 5
      CS(C)=O 1 17 1 7 5 5 5 5 5 5
      CS(=O)(=O)C 1 18 32 32 1 5 5 5 5 5 5
      [SiH4] 19 5 5 5 5
      C1CCC1 20 20 20 20 5 5 5 5 5 5 5 5
      C1CC1 22 22 22 5 5 5 5 5 5
      O=C(O)C 7 3 6 1 24 5 5 5
      OP(=O)(O)O 6 25 32 6 6 24 24 24
      P 26 71 71 71
      C=C1CCC1 2 30 20 20 20 5 5 5 5 5 5 5 5
      O 70 31 31
      CC(=O)[O-] 1 41 32 32 5 5 5
      [NH4+] 34 36 36 36 36
      C[O-] 1 35 5 5 5
      c1ccccc1 37 37 37 37 37 37 5 5 5 5 5 5
      n1ccccc1 38 37 37 37 37 37 5 5 5 5 5
      [nH]1cccc1 39 63 64 64 63 23 5 5 5 5
      Nc1ccccc1 40 37 37 37 37 37 37 28 28 5 5 5 5 5
      C#N 4 42 5
      NS(=O)(=O)C 43 18 32 32 1 28 28 5 5 5
      s1cccc1 44 63 64 64 63 5 5 5 5
      C[N+](=O)[O-] 1 45 32 32 5 5 5
      CN=O 1 46 7 5 5 5
      CN=[N+]=[N-] 1 9 53 47 5 5 5
      [OH3+] 49 50 50 50
      C=[OH+] 3 51 5 5 52
      C=[NH2+] 3 54 5 5 36 36
      NC=[NH2+] 55 57 55 36 36 5 36 36
      NC(N)=[NH2+] 56 57 56 56 36 36 36 36 36 36
      [nH+]1ccccc1 58 37 37 37 37 37 36 5 5 5 5 5
      o1cccc1 59 63 64 64 63 5 5 5 5
      C[N+]#[C-] 1 61 60 5 5 5
      C[N-]C 1 62 1 5 5 5 5 5 5
      c1ncc[nH]1 63 66 64 63 39 5 5 5 23
      c1cn[nH]c1 64 64 65 39 63 5 5 23 5
      C[N+](C)(C)[O-] 1 68 1 1 32 5 5 5 5 5 5 5 5 5
      [O-][n+]1ccccc1 32 69 37 37 37 37 37 5 5 5 5 5
      C[S-] 1 72 5 5 5
      CP=C 1 75 3 5 5 5 5 5
      c1nnn[n-]1 78 76 76 76 76 5
      [O-]Cl(=O)(=O)=O 32 77 32 32 32
      Oc1ccccc1 6 37 37 37 37 37 37 29 5 5 5 5 5
      OS(=O)(=O)O 6 18 32 32 6 33 33
      CN=S=O 1 48 74 32 5 5 5
      C[N+](=C)[O-] 1 67 3 32 5 5 5 5 5
      CS(=O)[O-] 1 73 32 32 5 5 5
      c1[nH]cc[nH+]1 80 81 78 78 81 5 36 5 5 36
      c1[n+]([O-])cc[nH]1 63 82 32 64 63 39 5 5 5 23
      [Fe+2] 87
      [Fe+3] 88
      [F-] 89
      [Cl-] 90
      [Br-] 91
      [Li+] 92
      [Na+] 93
      [K+] 94
      [Zn+2] 95
      [Ca+2] 96
      [Cu+] 97
      [Cu+2] 98
      [Mg+2] 99
      n1cc[nH][nH+]1 79 64 78 81 81 5 5 36 36
      """;

  private record Site(double alpha, double n, double a, double g, char role) {
    double radius() {
      return a * Math.sqrt(Math.sqrt(alpha));
    }
  }

  private record Pair(double radius, double depth) {}

  private static Pair mix(Site a, Site b) {
    double sum = a.radius() + b.radius();
    double delta = (a.radius() - b.radius()) / sum;
    boolean donor = a.role == 'D' || b.role == 'D';
    boolean acceptor = a.role == 'A' || b.role == 'A';
    double radius = sum / 2;
    if (!donor) radius *= 1 - .2 * Math.expm1(-12 * delta * delta);
    double divisor = Math.sqrt(a.alpha / a.n) + Math.sqrt(b.alpha / b.n);
    double depth = 181.16 * (a.alpha * a.g) * (b.alpha * b.g) / Math.pow(radius, 6) / divisor;
    return donor && acceptor ? new Pair(.8 * radius, depth / 2) : new Pair(radius, depth);
  }

  private final Map<Integer, Site> sites = new TreeMap<>();
  private final List<Map<Integer, Integer>> copies = List.of(new TreeMap<>(), new TreeMap<>());
  private MMFFMolecule molecule;

  @BeforeAll void prepare() throws Exception {
    var file = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/vanderwaals.csv");
    var lines = Files.readAllLines(file);
    assertEquals(97, lines.size());
    for (String line : lines.subList(2, lines.size())) {
      String[] r = line.split(",");
      var site = new Site(Double.parseDouble(r[1]), Double.parseDouble(r[2]),
          Double.parseDouble(r[3]), Double.parseDouble(r[4]), r[5].charAt(1));
      assertNull(sites.put(Integer.parseInt(r[0]), site));
    }
    assertEquals(95, sites.size());
    var combined = new StereoMolecule();
    var expected = new ArrayList<Integer>();
    for (int copy = 0; copy < 2; copy++) {
      for (String line : CASES.lines().toList()) {
        String[] fields = line.split(" ");
        var m = new SmilesParser().parseMolecule(fields[0]);
        ConformerGenerator.addHydrogenAtoms(m);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        assertEquals(fields.length - 1, m.getAllAtoms(), fields[0]);
        for (int i = 0; i < m.getAllAtoms(); i++) {
          expected.add(Integer.parseInt(fields[i+1]));
          m.setAtomMapNo(i, expected.size(), false);
        }
        combined.addMolecule(m);
      }
    }
    assertEquals(962, expected.size());
    combined.ensureHelperArrays(Molecule.cHelperNeighbours);
    molecule = new MMFFMolecule(combined);
    var seen = new HashSet<Integer>();
    for (int i = 0; i < molecule.getAllAtoms(); i++) {
      int id = molecule.getAtomMapNo(i) - 1;
      assertTrue(seen.add(id));
      int type = expected.get(id);
      assertEquals(type, molecule.getAtomType(i), "mapped index " + id);
      copies.get(id / 481).putIfAbsent(type, i);
    }
    assertEquals(962, seen.size());
    for (var copy : copies) assertEquals(sites.keySet(), copy.keySet());
  }

  @Test void mixedParameters() {
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var t = Tables.newMMFF94(variant);
      int pairs = 0;
      for (int x : sites.keySet())
        for (int y : sites.keySet()) {
          var a = sites.get(x);
          var b = sites.get(y);
          var expected = mix(a, b);
          int i = copies.get(0).get(x), j = copies.get(1).get(y);
          var term = new VanDerWaals(t, molecule, i, j);
          assertEquals(i, term.a1);
          assertEquals(j, term.a2);
          assertEquals(x, term.a1t);
          assertEquals(y, term.a2t);
          assertEquals(a.role, term.da1);
          assertEquals(b.role, term.da2);
          assertEquals(expected.radius, term.rstar_ij, 5 * Math.ulp(expected.radius));
          assertEquals(expected.depth, term.well_depth, 24 * Math.ulp(expected.depth));
          pairs++;
        }
      assertEquals(9025, pairs);
    }
  }

  @Test void bufferedPotential() {
    var t = Tables.newMMFF94(MMFF94);
    double[] position = new double[3 * molecule.getAllAtoms()];
    double[] gradient = new double[position.length];
    double[] zero = new double[position.length];
    double[] direction = {2./3, -2./3, 1./3};
    for (int x : sites.keySet())
      for (int y : sites.keySet()) {
        int i = copies.get(0).get(x), j = copies.get(1).get(y);
        var term = new VanDerWaals(t, molecule, i, j);
        var pair = mix(sites.get(x), sites.get(y));
        for (double q : new double[]{.55, .8, .95, 1, 1.1, 1.4, 2, 5}) {
          for (int k = 0; k < 3; k++) position[3*j+k] = direction[k] * pair.radius * q;
          double u = Math.pow(q, 7);
          double buffer = Math.pow(1.07 / (q + .07), 7);
          double energy = buffer * (.88 - 2*u) / (.12 + u);
          double slope = -7 * energy / (q + .07)
              - 7 * 1.12 * buffer * u / q / Math.pow(.12 + u, 2);
          assertEquals(energy, term.getEnergy(position) / pair.depth, 8e-14 * Math.abs(energy));
          term.getGradient(position, gradient);
          for (int k = 0; k < 3; k++) {
            double want = direction[k] * slope;
            assertEquals(want, gradient[3*j+k] * pair.radius / pair.depth, 5e-13 * Math.abs(want));
            assertEquals(-gradient[3*j+k], gradient[3*i+k]);
            gradient[3*i+k] = gradient[3*j+k] = position[3*j+k] = 0;
          }
        }
        assertArrayEquals(zero, gradient);
        assertArrayEquals(zero, position);
      }
  }

  @Test void hydrogenAndDetail() throws Exception {
    var file = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/atom.csv");
    Set<Integer> hydrogen = new HashSet<>();
    for (String line : Files.readAllLines(file).stream().skip(2).toList()) {
      var fields = line.split(",");
      if (fields[1].equals("1")) hydrogen.add(Integer.parseInt(fields[0]));
    }
    assertEquals(13, hydrogen.size());
    var t = Tables.newMMFF94(MMFF94);
    double[] position = new double[3 * molecule.getAllAtoms()];
    int skipped = 0;
    for (int x : sites.keySet())
      for (int y : sites.keySet()) {
        int i = copies.get(0).get(x), j = copies.get(1).get(y);
        var term = new VanDerWaals(t, molecule, i, j);
        position[3*j] = 4;
        var detail = new StringBuilder();
        double filtered = term.getEnergy(position, detail, "unit", true);
        if (hydrogen.contains(x) || hydrogen.contains(y)) {
          assertEquals(0, filtered);
          assertEquals("", detail.toString());
          skipped++;
        } else {
          assertEquals(term.getEnergy(position), filtered);
          assertTrue(detail.toString().startsWith("unit\tvanDerWaals\t"));
          assertTrue(detail.toString().contains("\t" + i + "," + j + "\t"));
        }
        position[3*j] = 0;
      }
    assertEquals(9025 - 82 * 82, skipped);
  }
}
