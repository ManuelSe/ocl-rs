import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import java.text.DecimalFormatSymbols;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class VectorGeometryAuditTest {
  private static MMFFMolecule mol(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  private static void xyz(Vector3 v, double x, double y, double z) {
    assertEquals(x, v.x, 0);
    assertEquals(y, v.y, 0);
    assertEquals(z, v.z, 0);
  }

  @Test
  void atomOffsets() throws Exception {
    var m = mol("CCO");
    ExtendedMolecule e = m;
    var pos = new double[3 * m.getAllAtoms()];
    Arrays.fill(pos, 42);
    var a = new Vector3(1, 2, 3);
    var b = new Vector3(-3, 5, -9);
    a.write(pos, 1);
    b.write(pos, 2);
    for (int i = 0; i < pos.length; i++) if (i < 3 || i >= 9) assertEquals(42, pos[i]);
    for (int i = 1; i <= 2; i++) {
      m.setAtomX(i, pos[3 * i]);
      m.setAtomY(i, pos[3 * i + 1]);
      m.setAtomZ(i, pos[3 * i + 2]);
    }
    for (var v : List.of(new Vector3(m, 1), new Vector3(e, 1), new Vector3(pos, 1), new Vector3(a)))
      xyz(v, 1, 2, 3);
    for (var v :
        List.of(new Vector3(m, 1, 2), new Vector3(e, 1, 2), new Vector3(pos, 1, 2), a.to(b)))
      xyz(v, -4, 3, -12);
    assertEquals(13, a.distance(b));
    assertThrows(IndexOutOfBoundsException.class, () -> new Vector3(pos, -1));
    assertThrows(IndexOutOfBoundsException.class, () -> a.write(pos, m.getAllAtoms()));
    char point = DecimalFormatSymbols.getInstance().getDecimalSeparator();
    assertEquals("(1.000,2.000,3.000)".replace('.', point), a.toString());
  }

  @Test
  void integerGeometry() {
    var vectors = new ArrayList<Vector3>();
    for (int x = -2; x <= 2; x++)
      for (int y = -2; y <= 2; y++) for (int z = -2; z <= 2; z++) vectors.add(new Vector3(x, y, z));
    xyz(new Vector3().normalise(), 0, 0, 0);
    xyz(new Vector3(1, 0, 0).cross(new Vector3(0, 1, 0)), 0, 0, 1);
    for (var a : vectors) {
      xyz(a.negate(), -a.x, -a.y, -a.z);
      double u = a.x * a.x + a.y * a.y + a.z * a.z;
      assertEquals(hypot(hypot(a.x, a.y), a.z), a.length(), 1e-15);
      if (u > 0) assertEquals(1, a.normalise().length(), 4e-16);
      for (var b : vectors) {
        xyz(a.add(b), a.x + b.x, a.y + b.y, a.z + b.z);
        xyz(a.sub(b), a.x - b.x, a.y - b.y, a.z - b.z);
        double v = b.x * b.x + b.y * b.y + b.z * b.z;
        double dot = a.x * b.x + a.y * b.y + a.z * b.z;
        assertEquals(dot, a.dot(b), 0);
        assertEquals(sqrt(u + v - 2 * dot), a.distance(b));
        var c = a.cross(b);
        double area2 = u * v - dot * dot;
        assertEquals(area2, c.dot(c), 0);
        assertEquals(0, c.dot(a), 0);
        assertEquals(0, c.dot(b), 0);
        xyz(b.cross(a), -c.x, -c.y, -c.z);
        if (u * v == 0) {
          assertTrue(Double.isNaN(a.angle(b)));
          assertTrue(Double.isNaN(a.cosAngle(b)));
        } else if (area2 > 0) {
          double theta = atan2(sqrt(area2), dot);
          assertEquals(theta, a.angle(b), 1e-14);
          assertEquals(cos(theta), a.cosAngle(b), 1e-15);
          assertEquals(a.angle(b), b.angle(a));
        }
      }
    }
  }

  @Test
  void bendControl() throws Exception {
    var t = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    var bend = new AngleBend(t, mol("CC#N"), 0, 1, 2);
    assertTrue(bend.isLinear);
    assertTrue(bend.ka > 0);
    assertEquals(0, bend.getEnergy(new double[] {1, 0, 0, 0, 0, 0, -1, 0, 0}));
    var v = new Vector3(1, 0, 0);
    assertEquals(0, v.angle(v));
    assertEquals(PI, v.angle(v.negate()));
    assertEquals(PI / 2, v.angle(new Vector3(0, 0, 1)));
    assertEquals(acos(-1.0 / 3), new Vector3(1, 1, 1).angle(new Vector3(1, -1, -1)), 1e-15);
  }

  @Test
  void roundedCosines() throws Exception {
    var v = new Vector3(1, 1, 1);
    var t = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    var bend = new AngleBend(t, mol("CC#N"), 0, 1, 2);
    var stretch = new StretchBend(t, mol("CCC"), 0, 1, 2);
    var oop = new OutOfPlane(t, mol("CC(=O)N"), 1, 0, 2, 3);
    assertTrue(oop.getKoop() > 0);
    double[] p = {1, 1, 1, 0, 0, 0, -1, -1, -1};
    double[] q = {0, 1, 1, 0, 0, 0, 1, 0, 2, 2, 1, -1};
    var g = new double[9];
    var h = new double[12];
    stretch.getGradient(p, g);
    oop.getGradient(q, h);
    assertEquals(Math.nextUp(1.0), v.cosAngle(v));
    assertTrue(Double.isNaN(v.angle(v)));
    assertTrue(Double.isNaN(v.angle(v.negate())));
    assertTrue(Double.isNaN(bend.getEnergy(p)));
    assertTrue(Double.isNaN(stretch.getEnergy(p)));
    assertTrue(Double.isNaN(oop.getEnergy(q)));
    assertTrue(Arrays.stream(g).anyMatch(Double::isNaN));
    assertTrue(Arrays.stream(h).anyMatch(Double::isNaN));
  }

  @Test
  void equalityControl() {
    var v = new Vector3(1, 2, 3);
    assertTrue(v.equals(new Vector3(v)));
    assertEquals(v.hashCode(), new Vector3(v).hashCode());
    assertFalse(v.equals(null));
    assertFalse(v.equals("x"));
    assertFalse(new Vector3().equals(new Vector3(.01, 0, 0)));
    assertFalse(v.equals(v.negate()));
  }

  @Test
  void equalityContract() {
    var a = new Vector3();
    var b = new Vector3(.0078125, 0, 0);
    var c = new Vector3(.015625, 0, 0);
    var set = new HashSet<Vector3>();
    set.add(a);
    assertTrue(a.equals(b));
    assertTrue(b.equals(c));
    assertFalse(a.equals(c));
    assertNotEquals(a.hashCode(), b.hashCode());
    assertFalse(set.contains(b));
    var signed = new Vector3(-0.0, 0, 0);
    assertTrue(a.equals(signed));
    assertNotEquals(a.hashCode(), signed.hashCode());
  }
}
