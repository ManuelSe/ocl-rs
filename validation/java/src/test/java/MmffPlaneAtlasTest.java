import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Integer.parseInt;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffPlaneAtlasTest {
  // mmffparam-001. Only static row 105 differs from the independent coefficient.
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);

  // RDKit 2025.09.3 on explicit-H molecules and the independently indexed CSV keys.
  // Row, input, center, center type, sorted neighbor types, MMFF94 and 94s k, fallback level.
  private static final String SITES = """
      0 C=C(C=C)C=C 1 2 2 2 2 0.02 0.02 3
      1 CC(=C)C 1 2 1 1 2 0.03 0.03 0
      2 CC(=C)C=C 1 2 1 2 2 0.027 0.027 0
      3 C=C(C)C=O 1 2 1 2 3 0.026 0.026 0
      4 CC=C 1 2 1 2 5 0.013 0.013 0
      5 C=C(C)c1ccccc1 1 2 1 2 37 0.032 0.032 0
      6 C=CC=C 1 2 2 2 5 0.013 0.013 0
      7 C=CC=O 1 2 2 3 5 0.012 0.012 0
      8 C=C 0 2 2 5 5 0.006 0.006 0
      9 C=CO 1 2 2 5 6 0.027 0.027 0
      10 C=Cc1ccccc1 1 2 2 5 37 0.017 0.017 0
      11 C=CN 1 2 2 5 40 0.012 0.012 0
      12 C=CC(=O)[O-] 1 2 2 5 41 0.008 0.008 0
      13 FC(F)=O 1 3 7 11 11 0.13 0.13 3
      14 CC(=O)C 1 3 1 1 7 0.146 0.146 0
      15 CC(=O)C=C 1 3 1 2 7 0.138 0.138 0
      16 CC(=O)C=O 1 3 1 3 7 0.134 0.134 0
      17 CC=O 1 3 1 5 7 0.122 0.122 0
      18 CC(=O)OC 1 3 1 6 7 0.141 0.141 0
      19 CC(=O)N 1 3 1 7 10 0.129 0.129 0
      20 CC(=O)c1ccccc1 1 3 1 7 37 0.138 0.138 0
      21 C=CC=O 2 3 2 5 7 0.113 0.113 0
      22 C=CC=N 2 3 2 5 9 0.081 0.081 0
      23 C=CC(=O)O 2 3 2 6 7 0.127 0.127 0
      24 C=CC(=O)N 2 3 2 7 10 0.116 0.116 0
      25 O=CC=O 1 3 3 5 7 0.113 0.113 0
      26 O=CC(=O)O 2 3 3 6 7 0.127 0.127 0
      27 C=O 0 3 5 5 7 0.103 0.103 0
      28 C=N 0 3 5 5 9 0.074 0.074 0
      29 C=[NH2+] 0 3 5 5 54 0.078 0.078 0
      30 OC=O 1 3 5 6 7 0.119 0.119 0
      31 NC=O 1 3 5 7 10 0.102 0.102 0
      32 NC=N 1 3 5 9 40 0.067 0.067 0
      33 OC(=O)c1ccccc1 1 3 6 7 37 0.127 0.127 0
      34 NC(=O)N 1 3 7 10 10 0.113 0.113 0
      35 O=C1CCC1 1 3 7 20 20 0.151 0.151 0
      36 NC(=N)N 1 3 9 40 40 0.057 0.057 0
      37 N 0 8 23 23 23 0.0 0.0 3
      38 ONC=O 1 10 3 6 28 -0.02 0.015 3
      39 CN(C)C=O 1 10 1 1 3 -0.02 0.015 0
      40 CN(O)C=O 1 10 1 3 6 -0.033 0.015 0
      41 CNC=O 1 10 1 3 28 -0.02 0.015 0
      42 O=CNC=O 2 10 3 3 28 -0.03 0.015 0
      43 NC=O 0 10 3 28 28 -0.019 0.015 0
      44 CS(C)=O 1 17 1 1 7 0.0 0.0 3
      45 CP(C)C 1 26 1 1 1 0.0 0.0 3
      46 C1=C(C)CC1 1 30 1 20 30 0.01 0.01 3
      47 C1=CCC1 0 30 5 20 30 0.008 0.008 0
      48 Fc1ccccc1 1 37 11 37 37 0.035 0.035 3
      49 Cc1ccccc1 1 37 1 37 37 0.04 0.04 0
      50 C=Cc1ccccc1 2 37 2 37 37 0.031 0.031 0
      51 O=Cc1ccccc1 2 37 3 37 37 0.027 0.027 0
      52 c1ccccc1 0 37 5 37 37 0.015 0.015 0
      53 n1ccccc1 1 37 5 37 38 0.046 0.046 0
      54 c1ccc2occc2c1 2 37 5 37 63 0.008 0.008 0
      55 c1ccc2occc2c1 8 37 5 37 64 0.012 0.012 0
      56 [O-][n+]1ccccc1 2 37 5 37 69 0.016 0.016 0
      57 n1cnccc1 1 37 5 38 38 0.084 0.084 0
      58 Oc1ccccc1 1 37 6 37 37 0.048 0.048 0
      59 Sc1ccccc1 1 37 15 37 37 0.025 0.025 0
      60 Nc1ccccc1 1 37 37 37 40 0.046 0.046 0
      61 Cn1nccc1 1 39 1 63 65 0.02 0.02 3
      62 Cn1cccc1 1 39 1 63 63 0.012 0.012 0
      63 [nH]1cccc1 0 39 23 63 63 -0.014 -0.014 0
      64 [nH]1nccc1 0 39 23 63 65 0.021 0.021 0
      65 [nH]1nccn1 0 39 23 65 65 0.062 0.062 0
      66 CNC=N 1 40 1 3 28 -0.005 0.03 3
      67 CNc1ccccc1 1 40 1 28 37 -0.006 0.03 0
      68 C=CN 2 40 2 28 28 -0.007 0.03 0
      69 NC=N 0 40 3 28 28 -0.007 0.03 0
      70 Nc1ccccc1 0 40 28 28 37 0.004 0.03 0
      71 OC(=O)[O-] 1 41 6 32 32 0.18 0.18 3
      72 CC(=O)[O-] 1 41 1 32 32 0.178 0.178 0
      73 C=CC(=O)[O-] 2 41 2 32 32 0.161 0.161 0
      74 [O-]C=O 1 41 5 32 32 0.158 0.158 0
      75 CNS(=O)(=O)C 1 43 1 18 28 0.0 0.0 3
      76 C[N+](=O)[O-] 1 45 1 32 32 0.15 0.15 3
      77 C[OH2+] 1 49 1 50 50 0.0 0.0 3
      78 [OH3+] 0 49 50 50 50 0.0 0.0 0
      79 C=[N+](C)C 1 54 1 1 3 0.02 0.02 3
      80 C=[NH+]C 1 54 1 3 36 0.016 0.016 0
      81 C=[NH2+] 1 54 3 36 36 0.018 0.018 0
      82 CN(C)C=[NH2+] 1 55 1 1 57 0.02 0.02 3
      83 CNC=[NH+]C 1 55 1 36 57 0.02 0.02 0
      84 NC=[NH2+] 0 55 36 36 57 0.02 0.02 0
      85 CN(C)C(N)=[NH2+] 1 56 1 1 57 0.02 0.02 3
      86 CNC(N)=[NH2+] 1 56 1 36 57 0.02 0.02 0
      87 NC(N)=[NH2+] 0 56 36 36 57 0.02 0.02 0
      88 CC(N)=[NH2+] 1 57 1 55 55 0.08 0.08 3
      89 NC=[NH2+] 1 57 5 55 55 0.038 0.038 0
      90 NC(N)=[NH2+] 1 57 56 56 56 0.158 0.158 0
      91 C[n+]1ccccc1 1 58 1 37 37 0.025 0.025 3
      92 [nH]1c(C)ccc1 1 63 1 39 64 0.05 0.05 3
      93 Cn1cccc1 2 63 5 39 64 0.019 0.019 0
      94 [nH]1cncc1 1 63 5 39 66 0.068 0.068 0
      95 s1cccc1 1 63 5 44 64 0.014 0.014 0
      96 s1cncc1 1 63 5 44 66 0.055 0.055 0
      97 o1cccc1 1 63 5 59 64 0.033 0.033 0
      98 o1cncc1 1 63 5 59 66 0.085 0.085 0
      99 c1ccc2[nH]ccc2c1 3 63 37 39 64 0.01 0.01 0
      100 [nH]1ccc(C)c1 3 64 1 63 64 0.04 0.04 3
      101 o1cccc1 2 64 5 63 64 0.006 0.006 0
      102 o1cncc1 3 64 5 63 66 0.043 0.043 0
      103 o1nccc1 2 64 5 64 65 0.052 0.052 0
      104 o1ncnc1 2 64 5 65 66 0.094 0.094 0
      105 c1ccc2occc2c1 7 64 37 63 64 -0.011 -0.011 0
      106 C=[N+](C)[O-] 1 67 1 3 32 0.07 0.07 3
      107 [O-][n+]1ncccc1 1 69 32 37 38 0.07 0.07 3
      108 [O-][n+]1ccccc1 1 69 32 37 37 0.067 0.067 0
      109 CS(=O)[O-] 1 73 1 32 32 0.0 0.0 3
      110 Cc1c[nH+]c[nH]1 1 78 1 78 81 0.045 0.045 3
      111 Cn1cc[nH+]c1 2 78 5 78 81 0.046 0.046 0
      112 Cc1[nH]cc[nH+]1 1 80 1 81 81 0.08 0.08 3
      113 Cn1cc[nH+]c1 5 80 5 81 81 0.057 0.057 0
      114 Cn1cc[nH+]c1 1 81 1 78 80 0.025 0.025 3
      115 Cn1cc[nH+]c1 4 81 36 78 80 0.016 0.016 0
      116 [O-][n+]1cc[nH]c1 1 82 32 63 64 0.0 0.0 3
      """;

  private record Site(int row, String smiles, int center, int type, int[] types,
                      double regular, double fixed, boolean wildcard) {
    double coefficient(String variant) {
      if (variant.equals(MMFF94)) return regular;
      return PIN && row == 105 ? -.010 : fixed;
    }

    String label() {
      return row + " " + smiles;
    }
  }

  private static List<Site> atlas() {
    var sites = new ArrayList<Site>();
    for (String line : SITES.lines().toList()) {
      var f = line.split(" ");
      assertEquals(10, f.length);
      assertEquals(sites.size(), parseInt(f[0]));
      assertTrue(f[9].equals("0") || f[9].equals("3"));
      sites.add(new Site(parseInt(f[0]), f[1], parseInt(f[2]), parseInt(f[3]),
          new int[]{parseInt(f[4]), parseInt(f[5]), parseInt(f[6])},
          Double.parseDouble(f[7]), Double.parseDouble(f[8]), f[9].equals("3")));
    }
    assertEquals(117, sites.size());
    assertEquals(28, sites.stream().filter(Site::wildcard).count());
    assertEquals(98, sites.stream().map(Site::smiles).distinct().count());
    return sites;
  }

  private static MMFFMolecule prepare(Site s) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(238);
    var mol = parser.parseMolecule(s.smiles);
    assertNotNull(mol, s.label());
    ConformerGenerator.addHydrogenAtoms(mol);
    mol.ensureHelperArrays(Molecule.cHelperCIP);
    var m = new MMFFMolecule(mol);
    assertEquals(3, m.getAllConnAtoms(s.center), s.label());
    assertEquals(s.type, m.getAtomType(s.center), s.label());
    var actual = new int[3];
    for (int i = 0; i < 3; i++)
      actual[i] = m.getAtomType(m.getConnAtom(s.center, i));
    Arrays.sort(actual);
    assertArrayEquals(s.types, actual, s.label());
    return m;
  }

  private static void key(Tables t, Site s) {
    assertEquals(117, t.oop.length());
    int[] key = s.wildcard ? new int[3] : s.types;
    assertEquals(s.type, t.oop.get(s.row, 1));
    assertEquals(key[0], t.oop.get(s.row, 0));
    assertEquals(key[1], t.oop.get(s.row, 2));
    assertEquals(key[2], t.oop.get(s.row, 3));
  }

  private static void assignments(Tables t, Site s, MMFFMolecule m, double k) {
    key(t, s);
    assertEquals(k, t.oop.getKoop(s.row), s.label());
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        if (i == j) continue;
        int a = m.getConnAtom(s.center, i);
        int b = m.getConnAtom(s.center, j);
        int d = m.getConnAtom(s.center, 3 - i - j);
        assertEquals(k, t.oop.getKoop(m, s.center, a, b, d), s.label());
        assertEquals(k, new OutOfPlane(t, m, s.center, a, b, d).getKoop(), s.label());
      }
    }
  }

  // Project c onto an orthonormal basis of the plane, removing the component
  // of b along a first. The residual norm is the unsigned normal displacement.
  private static double dot(double[] a, double[] b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
  }

  private static double[] delta(double[] p, int i, int j) {
    int a = 3*i, b = 3*j;
    return new double[]{p[a]-p[b], p[a+1]-p[b+1], p[a+2]-p[b+2]};
  }

  private static double sumEnergy(double[] p, int[] ids, double k) {
    double sum = 0;
    for (int i = 0; i < 3; i++) {
      double[] a = delta(p, ids[1+i], ids[0]);
      double[] b = delta(p, ids[1+(i+1)%3], ids[0]);
      double[] c = delta(p, ids[1+(i+2)%3], ids[0]);
      double ab = dot(a, b) / dot(a, a);
      for (int j = 0; j < 3; j++) b[j] -= ab * a[j];
      double x = dot(a, c) / dot(a, a);
      double y = dot(b, c) / dot(b, b);
      double radial = 0, height = 0;
      for (int j = 0; j < 3; j++) {
        double inPlane = x*a[j] + y*b[j];
        radial += inPlane * inPlane;
        height += (c[j] - inPlane) * (c[j] - inPlane);
      }
      double chi = Math.atan2(Math.sqrt(height), Math.sqrt(radial));
      sum += chi * chi;
    }
    return 143.9325 * k * sum / 2;
  }

  private static double derivative(double[] p, int[] ids, double k, int j, double h) {
    double saved = p[j];
    p[j] = saved + 2*h;
    double plus2 = sumEnergy(p, ids, k);
    p[j] = saved + h;
    double plus1 = sumEnergy(p, ids, k);
    p[j] = saved - h;
    double minus1 = sumEnergy(p, ids, k);
    p[j] = saved - 2*h;
    double minus2 = sumEnergy(p, ids, k);
    p[j] = saved;
    return (8*(plus1 - minus1) - (plus2 - minus2)) / (12*h);
  }

  // The three choices of displaced atom share the same oblique local frame.
  private static void assembled(Tables t, Site s, MMFFMolecule m, double k) {
    int[] ids = {s.center, m.getConnAtom(s.center, 0), m.getConnAtom(s.center, 1),
        m.getConnAtom(s.center, 2)};
    var terms = OutOfPlane.findIn(t, m).stream()
        .filter(term -> term.equals(ids[0], ids[1], ids[2], ids[3])).toList();
    assertEquals(3, terms.size(), s.label());
    double[][] xyz = {{0, 0, 0}, {1.2, .2, -.15}, {-.35, 1.5, .45}, {-.7, -.9, .45}};
    double[] base = new double[3*m.getAllAtoms()];
    for (int frame = 0; frame < 3; frame++) {
      double[] p = new double[base.length];
      double[] g = new double[base.length];
      Arrays.fill(g, .125);
      int sign = frame == 1 ? -1 : 1;
      for (int i = 0; i < 4; i++)
        for (int axis = 0; axis < 3; axis++)
          p[3*ids[i]+axis] = frame*(axis-1) + sign*xyz[i][(axis+frame)%3];
      double[] saved = p.clone();
      double e = 0;
      for (var term : terms) {
        assertEquals(k, term.getKoop(), s.label());
        e += term.getEnergy(p);
        term.getGradient(p, g);
      }
      assertArrayEquals(saved, p);
      assertEquals(sumEnergy(p, ids, k), e, 1e-13, s.label());
      for (int i : ids) {
        for (int axis = 0; axis < 3; axis++) {
          int j = 3*i + axis;
          if (frame == 0) base[j] = g[j] - .125;
          else assertEquals(sign * base[3*i + (axis+frame)%3], g[j] - .125, 2e-13, s.label());
          for (double h : new double[]{1./512, 1./1024}) {
            double expected = derivative(p, ids, k, j, h);
            assertEquals(expected, g[j] - .125, 3e-8, s.label());
          }
          g[j] = .125;
        }
      }
      for (double untouched : g) assertEquals(.125, untouched);
    }
  }

  @Test
  void tableToMolecule() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (Site s : atlas()) {
        if (s.row != 105) assignments(t, s, prepare(s), s.coefficient(variant));
      }
    }
  }

  @Test
  void obliqueGradients() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (Site s : atlas()) {
        if (s.row != 105) assembled(t, s, prepare(s), s.coefficient(variant));
      }
    }
  }

  // Three spokes of radius r at 120 degrees share a height h above the
  // central atom. Symmetry fixes their tangential derivatives at zero.
  private static void pyramid(Tables t, Site s, MMFFMolecule m, double k) {
    int center = s.center;
    int[] n = {m.getConnAtom(center, 0), m.getConnAtom(center, 1), m.getConnAtom(center, 2)};
    var terms = OutOfPlane.findIn(t, m).stream()
        .filter(term -> term.equals(center, n[0], n[1], n[2])).toList();
    assertEquals(3, terms.size());
    double root = Math.sqrt(3) / 2;
    double[] x = {1, -.5, -.5}, y = {0, root, -root};
    for (double r : new double[]{1, 1.5, 2}) {
      for (double slope : new double[]{-.5, -.2, -.01, 0, .01, .2, .5}) {
        double h = r*slope;
        double chi = Math.atan2(3*r*h, r*r - 2*h*h);
        double rate = 3*r*(r*r + 2*h*h) / ((r*r + h*h)*(r*r + 4*h*h));
        double axial = 143.9325 * k * chi * rate;
        double radial = -slope * axial;
        var p = new double[3*m.getAllAtoms()];
        var expected = new double[p.length];
        for (int i = 0; i < 3; i++) {
          p[3*n[i]] = r*x[i];
          p[3*n[i]+1] = r*y[i];
          p[3*n[i]+2] = h;
          expected[3*n[i]] = radial*x[i];
          expected[3*n[i]+1] = radial*y[i];
          expected[3*n[i]+2] = axial;
        }
        expected[3*center+2] = -3*axial;
        double energy = 0;
        var g = new double[p.length];
        for (var term : terms) {
          energy += term.getEnergy(p);
          term.getGradient(p, g);
        }
        assertEquals(1.5 * 143.9325 * k * chi*chi, energy, 3e-13, s.label());
        assertArrayEquals(expected, g, 2e-12, s.label());
      }
    }
  }

  @Test
  void pyramidInversion() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (Site s : atlas()) {
        if (s.row != 105) pyramid(t, s, prepare(s), s.coefficient(variant));
      }
    }
  }

  @Test
  void fusedCarbon() throws Exception {
    var site = atlas().get(105);
    assertEquals(-.011, site.fixed);
    var m = prepare(site);
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      double k = site.coefficient(variant);
      assignments(t, site, m, k);
      assembled(t, site, m, k);
      pyramid(t, site, m, k);
    }
  }
}
