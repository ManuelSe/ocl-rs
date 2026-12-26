import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.MMFF94;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Angle;
import com.actelion.research.chem.forcefield.mmff.type.Atom;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmffAngleAuditTest {
  // Neutral saturated sites. The first six can be centers or ring members.
  private record Element(int atomic, int valence, int type, double z, double c) {
    int typeIn(int ring) {
      if (atomic == 6 && ring == 3) return 22;
      if (atomic == 6 && ring == 4) return 20;
      return type;
    }
  }

  private static final List<Element> ELEMENTS = List.of(
      new Element(6, 4, 1, 2.494, 1.016), new Element(7, 3, 8, 2.711, 1.113),
      new Element(8, 2, 6, 3.045, 1.337), new Element(14, 4, 19, 2.350, .811),
      new Element(15, 3, 26, 2.350, 1.068), new Element(16, 2, 15, 2.980, 1.249),
      new Element(9, 1, 11, 2.847, 0), new Element(17, 1, 12, 2.909, 0),
      new Element(35, 1, 13, 3.017, 0), new Element(53, 1, 14, 3.086, 0));

  private static MMFFMolecule build(Element a, Element b, Element c, int ring) throws Exception {
    var m = new StereoMolecule();
    var sites = new ArrayList<>(List.of(a, b, c));
    if (ring == 4) sites.add(ELEMENTS.get(0));
    for (var site : sites) m.addAtom(site.atomic);
    for (int i = 1; i < sites.size(); i++) m.addBond(i - 1, i);
    if (ring > 0) m.addBond(ring - 1, 0);
    for (int i = 0; i < sites.size(); i++) {
      int degree = ring == 0 && i != 1 ? 1 : 2;
      for (int h = degree; h < sites.get(i).valence; h++) m.addBond(i, m.addAtom(1));
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var mm = new MMFFMolecule(m);
    for (int i = 0; i < sites.size(); i++)
      assertEquals(sites.get(i).typeIn(ring), mm.getAtomType(i), sites + " ring " + ring + " index " + i);
    return mm;
  }

  private record Key(int ring, int left, int center, int right) {}
  private record Row(int index, double force, double angle) {}

  private static List<String[]> read(String name) throws IOException {
    var file = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94",
        name + ".csv");
    return Files.readAllLines(file).stream().skip(2).map(s -> s.split(",")).toList();
  }

  private static class Inputs {
    final Map<Key, Row> rows = new HashMap<>();
    final Map<Integer, int[]> equivalents = new HashMap<>();
    final Map<List<Integer>, Double> lengths = new HashMap<>();
    final Map<Integer, double[]> radii = new HashMap<>();

    Inputs() throws IOException {
      for (var r : read("angle")) {
        var key = new Key(Integer.parseInt(r[0]), Integer.parseInt(r[1]),
            Integer.parseInt(r[2]), Integer.parseInt(r[3]));
        assertNull(rows.put(key, new Row(rows.size(), Double.parseDouble(r[4]), Double.parseDouble(r[5]))));
      }
      for (var r : read("def"))
        equivalents.put(Integer.parseInt(r[0]), Arrays.stream(r).mapToInt(Integer::parseInt).toArray());
      for (var r : read("bond"))
        if (r[0].equals("0"))
          lengths.put(List.of(Integer.parseInt(r[1]), Integer.parseInt(r[2])), Double.parseDouble(r[4]));
      for (var r : read("covrad"))
        radii.put(Integer.parseInt(r[0]), new double[]{Double.parseDouble(r[1]), Double.parseDouble(r[2])});
    }

    double length(Element a, Element b, int ring) {
      int i = a.typeIn(ring), j = b.typeIn(ring);
      var direct = lengths.get(List.of(Math.min(i, j), Math.max(i, j)));
      if (direct != null) return direct;
      var x = radii.get(a.atomic);
      var y = radii.get(b.atomic);
      return x[0] + y[0] - .085 * Math.pow(Math.abs(x[1] - y[1]), 1.4);
    }

    Row parameters(Element a, Element b, Element c, int ring, int[] hits) {
      int[] x = equivalents.get(a.typeIn(ring)), y = equivalents.get(c.typeIn(ring));
      Row row = null;
      int level = 0;
      while (level < 5) {
        row = rows.get(new Key(ring, Math.min(x[level], y[level]), b.typeIn(ring), Math.max(x[level], y[level])));
        if (row != null) break;
        level++;
      }
      hits[level]++;
      if (row == null) {
        assertEquals(3, ring);
        row = new Row(-1, 0, 60);
      }
      if (row.force != 0) return row;
      double r = length(a, b, ring), s = length(b, c, ring);
      double asymmetry = (r - s) / (r + s);
      double factor = ring == 3 ? .05 : ring == 4 ? .85 : 1;
      double k = 1.75 * factor * a.z * c.z * b.c * Math.exp(-2 * asymmetry * asymmetry)
          / (r + s) / Math.pow(Math.toRadians(row.angle), 2);
      return new Row(row.index, k, row.angle);
    }
  }

  private static void panel(int ring, int... expected) throws Exception {
    var inputs = new Inputs();
    var t = Tables.newMMFF94(MMFF94);
    int[] hits = new int[6];
    int limit = ring == 0 ? 10 : 6;
    for (var b : ELEMENTS.subList(0, 6))
      for (int i = 0; i < limit; i++)
        for (int j = i; j < limit; j++) {
          var a = ELEMENTS.get(i);
          var c = ELEMENTS.get(j);
          var r = inputs.parameters(a, b, c, ring, hits);
          var m = build(a, b, c, ring);
          for (int atom = 0; atom < m.getAllAtoms(); atom++) {
            boolean member = atom < ring;
            assertEquals(member ? 1 : 0, Atom.inRings(m, atom));
            for (int size = 3; size <= 5; size++)
              assertEquals(member && ring == size, Atom.inRingOfSize(m, atom, size));
          }
          for (int left : new int[]{0, 2}) {
            int right = 2 - left;
            assertEquals(ring, Angle.getType(t, m, left, 1, right));
            assertEquals(ring == 3 ? 5 : ring, Angle.getStbnType(t, m, left, 1, right));
            assertEquals(r.index, t.angle.index(m, left, 1, right));
            var term = new AngleBend(t, m, left, 1, right);
            assertFalse(term.isLinear);
            assertEquals(r.angle, term.theta0);
            assertEquals(r.force, term.ka, 12 * Math.ulp(r.force));
          }
        }
    assertArrayEquals(expected, hits);
  }

  @Test void acyclic() throws Exception {
    panel(0, 71, 0, 0, 7, 252, 0);
  }

  @Test void smallRings() throws Exception {
    panel(3, 6, 0, 0, 0, 57, 63);
    panel(4, 10, 0, 0, 1, 115, 0);
  }

  @Test void conjugatedAngles() throws Exception {
    var t = Tables.newMMFF94(MMFF94);
    // Sites 0,1,2 form the angle. Each set bit adds an exocyclic =CH2.
    for (int ring : new int[]{0, 3, 4}) {
      for (int bits = 0; bits < 8; bits++) {
        int count = Math.max(3, ring);
        var m = new StereoMolecule();
        for (int i = 0; i < count; i++) m.addAtom(6);
        for (int i = 1; i < count; i++) m.addBond(i - 1, i);
        if (ring > 0) m.addBond(0, ring - 1);
        for (int i = 0; i < 3; i++)
          if ((bits & (1 << i)) != 0) m.addBond(i, m.addAtom(6), Molecule.cBondTypeDouble);
        org.openmolecules.chem.conf.gen.ConformerGenerator.addHydrogenAtoms(m);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        var mm = new MMFFMolecule(m);
        boolean left = (bits & 3) == 3, right = (bits & 6) == 6;
        int bonds = (left ? 1 : 0) + (right ? 1 : 0);
        int expected = switch (ring) {
          case 3 -> new int[]{3, 5, 6}[bonds];
          case 4 -> new int[]{4, 7, 8}[bonds];
          default -> bonds;
        };
        // When only one bond is conjugated, its terminal type sorts first
        // in the three-ring (2 < 22) and last in the chain and four-ring.
        int stretch = switch (ring) {
          case 3 -> new int[]{5, 6, 8}[bonds];
          case 4 -> new int[]{4, 10, 11}[bonds];
          default -> new int[]{0, 2, 3}[bonds];
        };
        for (int a : new int[]{0, 2}) {
          assertEquals(expected, Angle.getType(t, mm, a, 1, 2 - a));
          assertEquals(stretch, Angle.getStbnType(t, mm, a, 1, 2 - a));
        }
        if (ring == 4) assertFalse(Angle.inRingOfSize(mm, 0, 2, 3, 4));
      }
    }
  }

  @Test void linearAndCubicBends() throws Exception {
    var t = Tables.newMMFF94(MMFF94);
    for (boolean linear : new boolean[]{false, true}) {
      var m = new StereoMolecule();
      m.addAtom(6);
      m.addAtom(linear ? 6 : 1);
      m.addBond(0, 1, linear ? Molecule.cBondTypeTriple : Molecule.cBondTypeSingle);
      m.addBond(0, m.addAtom(1));
      if (linear) m.addBond(1, m.addAtom(1));
      else {
        m.addBond(0, m.addAtom(1));
        m.addBond(0, m.addAtom(1));
      }
      m.ensureHelperArrays(Molecule.cHelperCIP);
      var mm = new MMFFMolecule(m);
      var term = new AngleBend(t, mm, 1, 0, 2);
      assertEquals(linear, term.isLinear);
      double k = linear ? .281 : .516;
      double ideal = linear ? 180 : 108.836;
      assertEquals(k, term.ka);
      assertEquals(ideal, term.theta0);
      for (int degrees = 30; degrees <= 175; degrees += 5) {
        double theta = Math.toRadians(degrees), cos = Math.cos(theta), sin = Math.sin(theta);
        double[] pos = new double[3 * mm.getAllAtoms()];
        pos[3] = 2;
        pos[6] = 3 * cos;
        pos[7] = 3 * sin;
        double delta = Math.toRadians(degrees - ideal);
        double cubic = -0.006981317 * 180 / Math.PI;
        double factor = 143.9325 * k;
        double energy = linear ? 2 * factor * Math.pow(Math.cos(theta / 2), 2)
            : factor * delta * delta * (1 + cubic * delta) / 2;
        double derivative = linear ? -factor * sin
            : factor * (delta + 1.5 * cubic * delta * delta);
        double[] expected = new double[pos.length], actual = new double[pos.length];
        expected[4] = -derivative / 2;
        expected[6] = -derivative * sin / 3;
        expected[7] = derivative * cos / 3;
        expected[0] = -expected[6];
        expected[1] = -expected[4] - expected[7];
        assertEquals(energy, term.getEnergy(pos), 5e-13);
        assertEquals(0, term.getEnergy(pos, new StringBuilder(), "unit", true));
        term.getGradient(pos, actual);
        assertArrayEquals(expected, actual, 2e-12);
      }
    }
  }
}
