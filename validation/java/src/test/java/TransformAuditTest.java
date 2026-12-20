import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.conf.Conformer;
import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.util.Base64;
import java.util.List;
import org.junit.jupiter.api.Test;

class TransformAuditTest {
  private static final Translation SHIFT = new Translation(1, -3, 2);
  private static final Rotation TURN =
      new Rotation(new double[][] {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}});
  private static final Scaling DOUBLE = new Scaling(2);

  private static TransformationSequence sequence(Transformation... operations) {
    var result = new TransformationSequence();
    for (var op : operations) result.addTransformation(op);
    return result;
  }

  private static void point(Transformation t, double x, double y, double z) {
    var a = new Coordinates(3, 4, -2);
    t.apply(a);
    assertArrayEquals(new double[] {x, y, z}, new double[] {a.x, a.y, a.z}, 0.0);
    double[] b = {3, 4, -2};
    t.apply(b);
    assertArrayEquals(new double[] {x, y, z}, b, 0.0);
  }

  private static String bytes(double... values) throws IOException {
    var out = new ByteArrayOutputStream();
    try (var data = new DataOutputStream(out)) {
      for (double value : values) data.writeDouble(value);
    }
    return Base64.getEncoder().encodeToString(out.toByteArray());
  }

  @Test
  void payloadControl() throws IOException {
    String t = bytes(1, -3, 2),
        s = bytes(2),
        r = bytes(0, 1, 0) + ";" + bytes(-1, 0, 0) + ";" + bytes(0, 0, 1) + ";";
    assertEquals("t " + t, SHIFT.encode());
    assertEquals("r " + r, TURN.encode());
    assertEquals("s " + s, DOUBLE.encode());
    point(Translation.decode(t), 4, 1, 0);
    point(Rotation.decode(r), -4, 3, -2);
    point(Scaling.decode(s), 6, 8, -4);
    assertNull(Transformation.decode("?"));
    for (Transformation op : List.of(SHIFT, TURN, DOUBLE)) {
      var seq = sequence(op);
      assertEquals(seq.encode(), Transformation.decode(seq.encode()).encode());
    }
  }

  @Test
  void standaloneEncoding() {
    for (Transformation op : List.of(SHIFT, TURN, DOUBLE)) {
      assertThrows(IllegalArgumentException.class, () -> Transformation.decode(op.encode()));
    }
  }

  @Test
  void nestedControl() {
    var seq = sequence(SHIFT, sequence(TURN, DOUBLE), SHIFT);
    point(seq, -1, 5, 2);
    var decoded = TransformationSequence.decode(seq.encode());
    assertEquals(seq.encode(), decoded.encode());
    assertEquals(3, decoded.getTransformations().size());
    point(decoded, -1, 5, 2);
    point(sequence(TURN, SHIFT, DOUBLE, SHIFT), -5, -3, 2);
    point(
        sequence(
            seq,
            new Translation(-1, 3, -2),
            new Scaling(0.5),
            TURN.getInvert(),
            new Translation(-1, 3, -2)),
        3,
        4,
        -2);
    point(sequence(), 3, 4, -2);
    point(Transformation.decode("{}"), 3, 4, -2);
  }

  @Test
  void emptyEncoding() {
    var empty = sequence();
    var mixed = sequence(empty, SHIFT);
    point(mixed, 4, 1, 0);
    assertEquals("}", empty.encode());
    assertNull(Transformation.decode(empty.encode()));
    point(Transformation.decode(mixed.encode()), 3, 4, -2);
  }

  @Test
  void wholeMoleculeAndConformer() {
    var mol = new StereoMolecule();
    int oxygen = mol.addAtom(8), hydrogen = mol.addAtom(1);
    mol.addBond(oxygen, hydrogen, 1);
    mol.ensureHelperArrays(StereoMolecule.cHelperNeighbours);
    assertEquals(1, mol.getAtoms());
    assertEquals(2, mol.getAllAtoms());
    mol.getAtomCoordinates(0).set(3, 4, -2);
    mol.getAtomCoordinates(1).set(3, 5, -2);
    var conf = new Conformer(mol);
    var op = sequence(SHIFT, TURN, DOUBLE);
    op.apply(conf);
    assertEquals(4, mol.getAtomY(0));
    op.apply(mol);
    for (int i = 0; i < 2; i++) {
      for (var xyz : List.of(conf.getCoordinates(i), mol.getAtomCoordinates(i))) {
        assertEquals(-2 - 2 * i, xyz.x);
        assertEquals(8, xyz.y);
        assertEquals(0, xyz.z);
      }
    }
    assertEquals(1, mol.getAllBonds());
  }

  @Test
  void parametersAndOwnership() {
    double[] input = {1, -3, 2};
    var reference = new Translation(input);
    var coord = new Coordinates(1, -3, 2);
    var copy = new Translation(coord);
    input[0] = 2;
    coord.x = 2;
    point(reference, 5, 1, 0);
    point(copy, 4, 1, 0);
    var zero = new Scaling(0);
    assertEquals(0, zero.getScalingFactor());
    point(zero, 0, 0, 0);
    zero.setScalingFactor(-0.5);
    point(zero, -1.5, -2, 1);
    var rotation = new Rotation();
    double[][] matrix = {{1, 0, 0}, {0, 0, 1}, {0, -1, 0}};
    rotation.setRotation(matrix);
    assertSame(matrix, rotation.getRotation());
    point(rotation, 3, 2, 4);
    point(sequence(rotation, rotation.getInvert()), 3, 4, -2);
    for (int sign : new int[] {-1, 1}) {
      var q = new Quaternion(0, sign, 0, 0);
      point(new TransformationSequence(q), 3, -4, 2);
    }
  }

  private static void rotor(double real, double z, double x1, double y1, double z1) {
    var q = new Quaternion(real, 0, 0, z);
    var sequence = new TransformationSequence(q);
    assertEquals(real, q.getQ0());
    assertEquals(z, q.getQ3());
    assertEquals(2, sequence.getTransformations().size());
    for (var transform : List.of(sequence, Transformation.decode(sequence.encode()))) {
      double[] point = {3, 4, -2};
      transform.apply(point);
      assertArrayEquals(new double[] {x1, y1, z1}, point, 1e-14);
    }
  }

  @Test
  void unitRotorControl() {
    rotor(1, 0, 3, 4, -2);
    rotor(0, 1, -3, -4, -2);
    rotor(0.6, 0.8, -4.68, 1.76, -2);
    rotor(-0.6, -0.8, -4.68, 1.76, -2);
    double[] point = {3, 4, -2};
    new TransformationSequence(new Quaternion(0, 0, 0, 0)).apply(point);
    for (double v : point) assertTrue(Double.isInfinite(v));
  }

  @Test
  void nonUnitRotor() {
    rotor(2, 0, 0.75, 1, -0.5);
    rotor(1, 1, -5.5, 1, -1);
    rotor(2, 2, -6.625, -0.5, -0.25);
    rotor(-1, -1, -5.5, 1, -1);
  }
}
