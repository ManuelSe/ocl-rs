import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.KabschAlignment;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.SymmetryCorrectedRMSDCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class AlignmentAuditTest {
  private static final double EPS = 1e-10;

  // Idealized alanine heavy atoms in NC(C)C(=O)O order, angstroms.
  private static Coordinates[] alanine() {
    return new Coordinates[] {
      new Coordinates(-0.51, 1.36, 0.13), new Coordinates(0, 0, 0),
      new Coordinates(-0.47, -0.69, -1.28), new Coordinates(1.52, 0.01, 0.04),
      new Coordinates(2.12, 1.04, 0.28), new Coordinates(2.15, -1.12, -0.19)
    };
  }

  private static Coordinates[] tetra() {
    return new Coordinates[] {
      new Coordinates(1,1,1), new Coordinates(1,-1,-1),
      new Coordinates(-1,1,-1), new Coordinates(-1,-1,1)
    };
  }

  private static Coordinates[] copy(Coordinates[] c) {
    return Arrays.stream(c).map(Coordinates::new).toArray(Coordinates[]::new);
  }

  private static int[][] pairs(int n) {
    int[][] map = new int[n][2];
    for (int i = 0; i < n; i++) map[i][0] = map[i][1] = i;
    return map;
  }

  private static double rms(Coordinates[] a, Coordinates[] b, int[][] map) {
    double sum = 0;
    for (int[] pair : map) {
      Coordinates u = a[pair[0]], v = b[pair[1]];
      sum += Math.pow(u.x-v.x, 2) + Math.pow(u.y-v.y, 2) + Math.pow(u.z-v.z, 2);
    }
    return Math.sqrt(sum / map.length);
  }

  private static void fit(Coordinates[] fixed, Coordinates[] moving, int[][] map) {
    var original = copy(fixed);
    var before = copy(moving);
    var first = new Coordinates();
    var last = new Coordinates();
    var rotation = new Matrix(3,3);
    new KabschAlignment(fixed, moving, map).align(first, rotation, last);
    assertEquals(0, rms(original, fixed, pairs(fixed.length)), EPS);
    assertEquals(1, rotation.det(), EPS);
    for (int i = 0; i < moving.length; i++) {
      var v = before[i].addC(first);
      double[] replay = new double[3];
      for (int j = 0; j < 3; j++)
        replay[j] = v.x*rotation.get(0,j) + v.y*rotation.get(1,j) + v.z*rotation.get(2,j);
      assertEquals(moving[i].x, replay[0]+last.x, EPS);
      assertEquals(moving[i].y, replay[1]+last.y, EPS);
      assertEquals(moving[i].z, replay[2]+last.z, EPS);
      for (int j = 0; j < i; j++)
        assertEquals(before[i].distance(before[j]), moving[i].distance(moving[j]), EPS);
    }
  }

  @Test
  void asymmetricRigidFit() {
    var random = new Random(74821);
    for (int sample = 0; sample < 32; sample++) {
      var fixed = alanine();
      var moving = new Coordinates[fixed.length];
      var indices = new ArrayList<>(List.of(0,1,2,3,4,5));
      Collections.shuffle(indices, random);
      var map = pairs(fixed.length);
      double angle = random.nextDouble() * 2 * Math.PI;
      double c = Math.cos(angle), s = Math.sin(angle);
      for (int i = 0; i < fixed.length; i++) {
        var v = fixed[i];
        map[i][1] = indices.get(i);
        moving[indices.get(i)] = new Coordinates(v.z+5, c*v.x-s*v.y-3, s*v.x+c*v.y+7);
      }
      assertTrue(rms(fixed,moving,map)>5);
      fit(fixed,moving,map);
      assertEquals(0, rms(fixed,moving,map), EPS);
      int temp = map[1][1];
      map[1][1] = map[2][1];
      map[2][1] = temp;
      fit(fixed,moving,map);
      assertTrue(rms(fixed,moving,map) > 0.1);
    }
  }

  @Test
  void reflectionAndScaleCannotBeFittedAway() {
    var fixed = tetra();
    var map = pairs(4);
    var reflected = tetra();
    for (var c : reflected) c.z = -c.z;
    fit(fixed, reflected, map);
    assertEquals(2, rms(fixed,reflected,map), EPS);
    var larger = tetra();
    for (var c : larger) c.set(1.25*c.x+4, 1.25*c.y-2, 1.25*c.z+1);
    fit(fixed, larger, map);
    assertEquals(Math.sqrt(3)/4, rms(fixed,larger,map), EPS);
    var flat = new Coordinates[] {new Coordinates(),new Coordinates(1,0,0),new Coordinates(0,2,0)};
    var moved = copy(flat);
    for (var c : moved) c.set(c.y, 0, c.x);
    fit(flat,moved,pairs(3));
    assertEquals(0, rms(flat,moved,pairs(3)), EPS);
  }

  @Test
  void mappedFitControl() {
    var fixed = tetra();
    var mobile = tetra();
    for (var c : mobile) c.x += 3;
    fit(fixed, mobile, pairs(4));
    assertEquals(0, rms(fixed, mobile, pairs(4)), EPS);
    var all = Arrays.copyOf(tetra(), 5);
    all[4] = new Coordinates(5,0,0);
    // Extracting only the selected atoms must be equivalent for the mapped RMSD.
    var trimmed = Arrays.copyOf(all, 4);
    fit(fixed, trimmed, pairs(4));
    assertEquals(0, rms(fixed, trimmed, pairs(4)), EPS);
  }

  private static double centroidOffset(Conformer c) {
    Coordinates heavy = new Coordinates();
    for (int i=0;i<4;i++) heavy.add(c.getCoordinates(i));
    return heavy.scaleC(0.25).distance(c.getCoordinates(4))/5;
  }

  @Test
  void unmappedCentroid() {
    // alignment-001. A spectator moves an already perfect fit.
    for (boolean extraReference : new boolean[] {true,false}) {
      var larger = Arrays.copyOf(tetra(),5);
      larger[4] = new Coordinates(5,0,0);
      var smaller = tetra();
      var a = extraReference ? larger : smaller;
      var b = extraReference ? smaller : larger;
      assertEquals(0, rms(a,b,pairs(4)));
      fit(a,b,pairs(4));
      assertEquals(1, rms(a,b,pairs(4)), EPS);
    }
    var m = new SmilesParser().parseMolecule("FC(Cl)Br");
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(4, m.getAtoms());
    assertEquals(5, m.getAllAtoms());
    var ref = new Conformer(m);
    double[] lengths = {1.35,0,1.78,1.94,1.09};
    int k = 0;
    for (int i = 0; i < lengths.length; i++)
      ref.getCoordinates(i).set(i == 1 ? new Coordinates()
          : tetra()[k++].scaleC(lengths[i]/Math.sqrt(3)));
    var fit = new Conformer(ref);
    fit.getCoordinates(4).scale(1.1);
    double bound = Math.abs(centroidOffset(ref) - centroidOffset(fit));
    assertTrue(bound > 0.02);
    new KabschAlignment(ref, fit).align();
    double error = rms(ref.getCoordinates(), fit.getCoordinates(), pairs(4));
    assertTrue(error >= bound - EPS, "review the heavy-atom mapping");
  }

  private static Coordinates turn(Quaternion q, Coordinates c) {
    var v = new Coordinates(c);
    new Rotation(q.getRotMatrix().getArray()).apply(v);
    return v;
  }

  private static Quaternion z(double angle) {
    return new Quaternion(new Coordinates(0,0,1), angle);
  }

  @Test
  void signedAxisAndSequenceRoundTrip() {
    for (double a : new double[] {0, 1e-8, -0.4, Math.PI/2, Math.PI, -Math.PI}) {
      var q = z(a);
      assertEquals(1, q.normSquared(), EPS);
      var rotation = new Rotation(q.getRotMatrix().getArray());
      var seq = new TransformationSequence();
      seq.addTransformation(rotation);
      seq.addTransformation(new Translation(3,-2,1));
      var decoded = TransformationSequence.decode(seq.encode());
      for (var v : alanine()) {
        var expected = new Coordinates(v.x*Math.cos(a)-v.y*Math.sin(a),
            v.x*Math.sin(a)+v.y*Math.cos(a),v.z);
        assertEquals(0, turn(q,v).distance(expected), EPS);
        var r = new Coordinates(expected);
        rotation.getInvert().apply(r);
        assertEquals(0, r.distance(v), EPS);
        double[] xyz = {v.x,v.y,v.z};
        decoded.apply(xyz);
        assertArrayEquals(new double[] {expected.x+3,expected.y-2,expected.z+1}, xyz, EPS);
      }
    }
  }

  @Test
  void oddHalfTurnsLost() {
    // alignment-003. Each selected angle loses an odd multiple of pi.
    for (double a : new double[] {1.5*Math.PI, -1.5*Math.PI, 3*Math.PI, -3*Math.PI}) {
      var v = turn(z(a), new Coordinates(1,0,0));
      assertEquals(-Math.cos(a), v.x, EPS);
      assertEquals(-Math.sin(a), v.y, EPS);
    }
  }

  @Test
  void compositionControl() {
    var a = z(Math.PI/2);
    var b = z(-Math.PI/2);
    for (var c : alanine()) {
      assertEquals(0, turn(b,turn(a,c)).distance(c), EPS);
      assertEquals(0, turn(a,turn(a,c)).distance(turn(z(Math.PI),c)), EPS);
    }
    a.multiply(new Quaternion(1,0,0,0));
    assertEquals(1, a.normSquared(), EPS);
    assertEquals(1, turn(a,new Coordinates(1,0,0)).y, EPS);
  }

  @Test
  void overwrittenQuaternion() {
    // alignment-002. The result must also be valid when the right operand aliases this.
    var q = new Quaternion(1,0,0,0);
    var rhs = z(Math.PI/2);
    q.multiply(rhs);
    assertEquals(0.75, q.normSquared(), EPS);
    assertEquals(0.5, q.getQ3(), EPS);
    assertEquals(1, rhs.normSquared(), EPS);
    rhs.multiply(rhs);
    assertEquals(0, rhs.normSquared(), EPS);
    var x = new Quaternion(new Coordinates(1,0,0), Math.PI/2);
    var y = new Quaternion(new Coordinates(0,1,0), Math.PI/2);
    x.multiply(y);
    assertEquals(0.5, x.getQ0(), EPS);
    assertEquals(0.5, x.getQ1(), EPS);
    assertEquals(Math.sqrt(0.125), x.getQ2(), EPS);
    assertEquals(Math.sqrt(0.125), x.getQ3(), EPS);
  }

  private static double minimum(Coordinates[] a, Coordinates[] b, int i, int used) {
    if (i == a.length) return 0;
    double best = Double.POSITIVE_INFINITY;
    for (int j = 0; j < b.length; j++)
      if ((used & (1<<j)) == 0)
        best = Math.min(best, a[i].distanceSquared(b[j]) + minimum(a,b,i+1,used|(1<<j)));
    return best;
  }

  @Test
  void fixedPoseSymmetryAssignment() {
    var mol = new SmilesParser().parseMolecule("c1ccccc1");
    mol.ensureHelperArrays(Molecule.cHelperCIP);
    var ref = new Conformer(mol);
    var moving = new Conformer(mol);
    for (int i = 0; i < 6; i++) {
      double angle = i*Math.PI/3;
      ref.getCoordinates(i).set(1.4*Math.cos(angle), 1.4*Math.sin(angle), 0);
    }
    for (int shift = 0; shift < 6; shift++) {
      for (int i = 0; i < 6; i++) {
        var v = ref.getCoordinates((shift+i)%6);
        moving.getCoordinates(i).set(v.x+0.05*i, v.y-0.03*i, 0.4);
      }
      double best = Math.sqrt(minimum(ref.getCoordinates(),moving.getCoordinates(),0,0)/6);
      assertTrue(best >= 0.4);
      assertEquals(best, new SymmetryCorrectedRMSDCalculator(ref,moving).calculate(), EPS);
      assertEquals(best, new SymmetryCorrectedRMSDCalculator(moving,ref).calculate(), EPS);
    }
  }
}
