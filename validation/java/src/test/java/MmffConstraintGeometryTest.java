import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.ForceField;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.*;
import java.util.*;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffConstraintGeometryTest {
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);

  @BeforeAll
  static void setup() {
    for (String name : VARIANTS) initialize(name);
  }

  private static MMFFMolecule explicit(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  private static ForceFieldMMFF94 field(MMFFMolecule m, String variant, boolean torsions) {
    return new ForceFieldMMFF94(
        m,
        variant,
        Map.of(
            "torsion angle",
            torsions,
            "angle bend",
            false,
            "stretch bend",
            false,
            "bond stretch",
            false,
            "out of plane",
            false,
            "electrostatic",
            false,
            "van der waals",
            false));
  }

  private static double[] numeric(EnergyTerm t, double[] p, double h) {
    double[] g = new double[p.length];
    for (int i = 0; i < p.length; i++) {
      var a = p.clone();
      var b = p.clone();
      a[i] += h;
      b[i] -= h;
      g[i] = (t.getEnergy(a) - t.getEnergy(b)) / (2 * h);
    }
    return g;
  }

  private static double[] reference(MMFFMolecule m) {
    var p = new double[3 * m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      p[3 * i] = i;
      p[3 * i + 1] = 2 - i;
      p[3 * i + 2] = 1;
      m.getAtomCoordinates(i).set(i, 2 - i, 1);
    }
    return p;
  }

  @Test
  void multiAtom() {
    var m = explicit("CCO");
    var ref = reference(m);
    double[] xyz = ref.clone();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      double[] delta =
          switch (i) {
            case 0 -> new double[] {0, 0, .25};
            case 1 -> new double[] {1, 2, 2};
            case 2 -> new double[] {-2, 1, -2};
            default -> new double[] {5, -6, 7};
          };
      for (int j = 0; j < 3; j++) xyz[3 * i + j] += delta[j];
    }
    for (double k : new double[] {0, 1, 2, 50}) {
      var term = new MMFFPositionConstraint(m, k, .5);
      var row = new StringBuilder();
      assertEquals(6.25 * k, term.getEnergy(xyz));
      assertEquals(6.25 * k, term.getEnergy(xyz, row, "abc", true));
      assertTrue(row.toString().startsWith("abc\tposConstraint\tNaN\tNaN\tall\t"));
      assertEquals(6.25 * k, Double.parseDouble(row.toString().trim().split("\t")[5]));
      assertEquals(6.25 * k, term.getEnergy(xyz, null, null, false));
      double[] d = new double[xyz.length];
      for (int i = 3; i < 9; i++) d[i] = k * (xyz[i] - ref[i]) * 5 / 6;
      for (double h : new double[] {1e-4, 1e-5}) assertArrayEquals(d, numeric(term, xyz, h), 2e-7);
      if (k == 1) {
        double[] g = new double[d.length];
        Arrays.fill(g, 7);
        term.getGradient(xyz, g);
        for (int i = 0; i < d.length; i++) assertEquals(7 + d[i], g[i], 1e-12);
        var f = field(m, MMFF94, false);
        f.addEnergyTerm(term);
        f.setState(xyz);
        ForceField api = f;
        assertEquals(6.25, api.getTotalEnergy());
        assertEquals(.1, api.updateGradient());
        f.setFixedAtoms(new int[] {1});
        f.zeroGradient();
        // addGradient re-evaluates the unprojected field.
        g = new double[xyz.length];
        f.addGradient(g);
        for (int i = 0; i < d.length; i++) assertEquals(.1 * d[i], g[i], 1e-12);
        assertEquals(6.25, f.getTotalEnergy(null, true));
        assertEquals(0, f.run_minimiser(100, 1e-7, 1e-10));
        assertEquals(3.125, f.getTotalEnergy(), 1e-9);
        double[] finalState = f.getCurrentPositions();
        for (int i = 0; i < d.length; i++) if (i / 3 != 2) assertEquals(xyz[i], finalState[i]);
      }
    }
  }

  @Test
  void flatBoundary() {
    var m = explicit("O");
    var ref = reference(m);
    for (double radius : new double[] {0, .5, 2}) {
      var all = new MMFFPositionConstraint(m, 1, radius);
      var ext = new MMFFExternalPositionConstraint(m, 0, Arrays.copyOf(ref, 3), 1, radius);
      for (double r : new double[] {0, .25, .5, 1, 2, 3}) {
        double[] p = ref.clone();
        p[0] += r;
        double excess = Math.max(0, r - radius);
        double[] expected = new double[p.length];
        expected[0] = excess;
        assertEquals(excess * excess / 2, all.getEnergy(p));
        assertEquals(excess * excess / 2, ext.getEnergy(p));
        double[] g = new double[p.length];
        all.getGradient(p, g);
        ext.getGradient(p, g);
        assertEquals(2 * excess, g[0]);
        for (int i = 1; i < g.length; i++) assertEquals(0, g[i]);
        // At a positive boundary the centered difference is h/4 along +x.
        for (double h : new double[] {1e-4, 1e-5}) {
          expected[0] = r == radius && r > 0 ? h / 4 : excess;
          for (EnergyTerm t : List.of(all, ext))
            assertArrayEquals(expected, numeric(t, p, h), 1e-9);
        }
      }
    }
    // Existing denominator floor at very small positive displacements.
    var p = ref.clone();
    p[0] = 1e-9;
    for (EnergyTerm t :
        List.of(
            new MMFFPositionConstraint(m, 1, 0),
            new MMFFExternalPositionConstraint(m, 0, Arrays.copyOf(ref, 3), 1, 0))) {
      double[] g = new double[p.length];
      t.getGradient(p, g);
      assertEquals(1e-9, numeric(t, p, 1e-11)[0], 1e-21);
      assertEquals(1e-10, g[0], 1e-23);
    }
  }

  @Test
  void references() {
    var m = explicit("O");
    var xyz = reference(m);
    var all = new MMFFPositionConstraint(m, 1, 0);
    var ref = Arrays.copyOf(xyz, 3);
    var external = new MMFFExternalPositionConstraint(m, 0, ref, 1, 0);
    m.getAtomCoordinates(0).add(3, 4, 0);
    assertEquals(0, all.getEnergy(xyz));
    assertEquals(0, external.getEnergy(xyz));
    ref[0] += 3;
    ref[1] += 4;
    assertEquals(12.5, external.getEnergy(xyz));
    assertEquals(0, all.getEnergy(xyz));
    for (int i = 1; i < 3; i++) {
      var h =
          new MMFFExternalPositionConstraint(
              m, i, Arrays.copyOfRange(xyz, 3 * i, 3 * i + 3), 2, .5);
      var p = xyz.clone();
      p[3 * i + 1] += 3;
      p[3 * i + 2] += 4;
      assertEquals(0, all.getEnergy(p));
      assertEquals(20.25, h.getEnergy(p));
      var row = new StringBuilder("keep");
      assertEquals(0, h.getEnergy(p, row, "ignored", true));
      assertEquals("keep", row.toString());
      double[] d = new double[p.length];
      d[3 * i + 1] = 5.4;
      d[3 * i + 2] = 7.2;
      assertArrayEquals(d, numeric(h, p, 1e-5), 1e-8);
    }
  }

  @Test
  void filteredControls() {
    var water = explicit("O");
    double[] xyz = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    var sb = new StretchBend(mTables.get(MMFF94), water, 1, 0, 2);
    var es = new Electrostatic(water, 0, 1, Separation.Relation.ONE_X, -.8, .4);
    for (boolean skip : List.of(false, true)) {
      var row = new StringBuilder();
      assertEquals(
          skip ? 0 : 143.9325 * Math.toRadians(90 - 103.978) * .210 * 2 * (1 - .969),
          sb.getEnergy(xyz, row, "s", skip),
          1e-12);
      assertEquals(skip ? 0 : -332.0716 * .32 / 1.05, es.getEnergy(xyz, row, "e", skip), 1e-12);
      assertEquals(skip ? 0 : 2, row.toString().lines().count());
    }
  }

  private static int attachedH(MMFFMolecule m, int atom) {
    for (int i = 0; i < m.getAllConnAtoms(atom); i++) {
      int h = m.getConnAtom(atom, i);
      if (m.getAtomicNo(h) == 1) return h;
    }
    throw new AssertionError();
  }

  private static void quarterTurn(
      Tables table, MMFFMolecule m, int a, int b, int c, int d, double expected, boolean hydrogen) {
    var t = new TorsionAngle(table, m, a, b, c, d);
    var p = new double[3 * m.getAllAtoms()];
    p[3 * a + 1] = 1;
    p[3 * c] = p[3 * d] = 1;
    p[3 * d + 2] = 1;
    var row = new StringBuilder();
    assertEquals(expected, t.getEnergy(p), 1e-12);
    assertEquals(expected, t.getEnergy(p, row, "unfiltered", false), 1e-12);
    assertEquals(
        "unfiltered\ttorsion\t90\t\t" + a + "," + b + "," + c + "," + d,
        row.toString().trim().substring(0, row.toString().trim().lastIndexOf('\t')));
    row.setLength(0);
    boolean filter = hydrogen && !PIN;
    assertEquals(filter ? 0 : expected, t.getEnergy(p, row, "filtered", true), 1e-12);
    assertEquals(filter, row.isEmpty());
    assertEquals(filter ? 0 : expected, t.getEnergy(p, null, null, true), 1e-12);
    double[] g = new double[p.length];
    t.getGradient(p, g);
    assertArrayEquals(numeric(t, p, 1e-5), g, 1e-8);
  }

  // force-019
  @Test
  void torsionHydrogens() {
    for (String name : VARIANTS) {
      Tables table = mTables.get(name);
      var ethane = explicit("CC");
      var propane = explicit("CCC");
      var isotope = explicit("[2H]CCC");
      assertEquals(2, isotope.getAtomMass(0));
      quarterTurn(table, isotope, 0, 1, 2, 3, -.1785, true);
      var butane = explicit("CCCC");
      // MMFF torsion.csv at 90 degrees gives (V1+2V2+V3)/2.
      quarterTurn(table, ethane, attachedH(ethane, 0), 0, 1, attachedH(ethane, 1), -1.087, true);
      quarterTurn(table, propane, attachedH(propane, 0), 0, 1, 2, -.1785, true);
      quarterTurn(table, propane, 2, 1, 0, attachedH(propane, 0), -.1785, true);
      quarterTurn(table, butane, 0, 1, 2, 3, .8985, false);
      var f = field(ethane, name, true);
      var p = new double[24];
      p[3] = 1.5;
      for (int a = 0; a < 2; a++) {
        int n = 0;
        for (int i = 0; i < ethane.getAllConnAtoms(a); i++) {
          int index = ethane.getConnAtom(a, i);
          if (index < 2) continue;
          double theta = a * Math.PI / 2 + 2 * Math.PI * n++ / 3;
          p[3 * index] = a == 0 ? -.3 : 1.8;
          p[3 * index + 1] = Math.cos(theta);
          p[3 * index + 2] = Math.sin(theta);
        }
        assertEquals(3, n);
      }
      f.setState(p);
      var detail = new StringBuilder();
      // First two cosine sums cancel, all third harmonics vanish. Nine constant terms remain.
      assertEquals(-3.546, f.getTotalEnergy(detail, false), 1e-11);
      assertEquals(10, detail.toString().lines().count());
      detail.setLength(0);
      assertEquals(PIN ? -3.546 : 0, f.getTotalEnergy(detail, true), 1e-11);
      assertEquals(PIN ? 10 : 1, detail.toString().lines().count());
      assertEquals(-3.546, f.getTotalEnergy(), 1e-11);
    }
  }

  // force-020
  @Test
  void externalRows() {
    var m = explicit("O");
    var f = field(m, MMFF94, false);
    var p = reference(m);
    f.setState(p);
    for (int i = 0; i < 3; i++) {
      var ref = Arrays.copyOfRange(p, 3 * i, 3 * i + 3);
      ref[0] += 1;
      var t = new MMFFExternalPositionConstraint(m, i, ref, 2, 0);
      var row = new StringBuilder();
      assertEquals(1, t.getEnergy(p, row, "id", false));
      assertEquals("id\textPosConstraint\t1\t0\t" + (PIN ? "all" : i) + "\t1\n", row.toString());
      f.addEnergyTerm(t);
    }
    var detail = new StringBuilder();
    assertEquals(3, f.getTotalEnergy(detail, false));
    var rows = detail.toString().lines().toList();
    assertEquals("no\ttype\tis_property\topt_property\tatoms\tenergy", rows.getFirst());
    assertEquals(4, rows.size());
    for (int i = 0; i < 3; i++)
      assertEquals(
          (i + 1) + "\textPosConstraint\t1\t0\t" + (PIN ? "all" : i) + "\t1", rows.get(i + 1));
    detail.setLength(0);
    assertEquals(1, f.getTotalEnergy(detail, true));
    assertEquals(rows.subList(0, 2), detail.toString().lines().toList());
  }

  @Test
  void vocabulary() {
    var chain = explicit("CCCCC");
    var sep = new Separation(chain);
    var names = List.of("ONE_ONE", "ONE_TWO", "ONE_THREE", "ONE_FOUR", "ONE_X");
    assertEquals(5, Separation.Relation.values().length);
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        assertSame(Separation.Relation.valueOf(names.get(Math.abs(i - j))), sep.get(i, j));
    assertEquals(3, RingBoolean.values().length);
    for (String text : List.of("c1ccccc1", "C1CCCCC1")) {
      var m = explicit(text);
      assertTrue(m.isSetRingMMFFAromaticity(0));
      assertSame(
          RingBoolean.valueOf(text.startsWith("c") ? "TRUE" : "FALSE"),
          Atom.ringIsMMFFAromatic(m, 0));
    }
    assertSame(RingBoolean.NOT_SET, RingBoolean.valueOf("NOT_SET"));
    assertThrows(IllegalArgumentException.class, () -> RingBoolean.valueOf("unknown"));
    assertNull(new BadRingAromException().getMessage());
    assertNull(new BadAtomTypeException().getMessage());
    assertEquals("ring", new BadRingAromException("ring").getMessage());
    assertEquals("atom", new BadAtomTypeException("atom").getMessage());
    // Public no-argument constructors on otherwise static helper classes.
    assertEquals(
        List.of(
            Csv.class,
            Sdf.class,
            Search.class,
            Angle.class,
            Atom.class,
            Bond.class,
            Charge.class,
            Torsion.class),
        List.of(
                new Csv(),
                new Sdf(),
                new Search(),
                new Angle(),
                new Atom(),
                new Bond(),
                new Charge(),
                new Torsion())
            .stream()
            .map(Object::getClass)
            .toList());
  }
}
