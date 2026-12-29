import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.*;
import com.actelion.research.chem.alignment3d.transformation.*;
import com.actelion.research.chem.conf.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class CoordinateOverloadTest {
  private static final boolean PIN = true;
  static final double[][] QUARTER = {{0,1,0},{-1,0,0},{0,0,1}};

  @Test
  void primitiveAndObjectTransforms() {
    var shift = new Translation(-2, 5, 1);
    var turn = new Rotation(QUARTER);
    var scale = new Scaling(.5);
    var move = new TransformationSequence();
    move.addTransformation(shift);
    move.addTransformation(turn);
    move.addTransformation(scale);
    for (int x = -2; x <= 2; x++)
      for (int y = -2; y <= 2; y++)
        for (int z = -2; z <= 2; z++) {
          double[] want = {-(y+5)*.5, (x-2)*.5, (z+1)*.5};
          var p = new Coordinates(x,y,z);
          shift.apply(p);
          turn.apply(p);
          scale.apply(p);
          assertArrayEquals(want, new double[]{p.x,p.y,p.z}, 0);
          double[] a = {x,y,z};
          shift.apply(a);
          turn.apply(a);
          scale.apply(a);
          assertArrayEquals(want, a, 0);
          double[] b = {x,y,z};
          move.apply(b);
          assertArrayEquals(want, b, 0);
        }
    StereoMolecule m = new StereoMolecule();
    for (int z : new int[]{8,1,1}) m.addAtom(z);
    m.addBond(0,1,1);
    m.addBond(0,2,1);
    for (int i=0; i<3; i++) m.getAtomCoordinates(i).set(i,0,i-2);
    Transformation t = shift;
    t.apply(m);
    for (int i=0; i<3; i++)
      assertEquals(0, m.getAtomCoordinates(i).distance(new Coordinates(i-2,5,i-1)), 0);
  }

  @Test
  void unitQuaternion() {
    for (int i = 1; i <= 64; i++) {
      var q = new Quaternion(i, -i, 2*i, 3*i);
      q.normalize();
      assertEquals(1, q.normSquared(), 1e-14);
      assertEquals(-1 / Math.sqrt(15), q.getQ1(), 1e-14);
      var r = Quaternion.getRandomRotation();
      assertEquals(1, r.normSquared(), 1e-14);
      var m = r.getRotMatrix();
      for (int a=0; a<3; a++)
        for (int b=0; b<3; b++) {
          double dot=0;
          for (int k=0; k<3; k++) dot+=m.get(a,k)*m.get(b,k);
          assertEquals(a == b ? 1 : 0, dot, 1e-14);
        }
    }
  }

  @Test
  void descriptorAwareLoading() {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.getAtomCoordinates(0).set(0,1,0);
    m.getAtomCoordinates(1).set(0,0,0);
    m.getAtomCoordinates(2).set(1,0,0);
    m.getAtomCoordinates(3).set(1,.5,.866);
    var c = new Canonizer(m, Canonizer.COORDS_ARE_3D);
    String id = c.getIDCode(), xyz = c.getEncodedCoordinates(true);
    var decoded = new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(id,xyz);
    var helper = new TorsionDescriptorHelper(decoded,true);
    var a = new ConformerSet(id+" "+xyz, helper);
    var b = new ConformerSet(id.getBytes(StandardCharsets.UTF_8), xyz.getBytes(StandardCharsets.UTF_8), helper);
    var repeated = new ConformerSet(id+" "+xyz+" "+xyz,helper);
    for (var set : List.of(a,b,repeated)) {
      assertEquals(1, set.size());
      var other = new Conformer(decoded);
      assertNull(other.getTorsionDescriptor());
      assertTrue(set.contains(other));
      assertNotNull(other.getTorsionDescriptor());
      assertFalse(set.add(other));
      assertEquals(1, set.size());
    }
    var noHelper = new ConformerSet();
    var first = new Conformer(decoded);
    assertTrue(noHelper.add(first));
    assertFalse(noHelper.contains(first));
    assertTrue(noHelper.contains((Object) first));
    assertTrue(noHelper.add(first));
    assertEquals(2, noHelper.size());
  }

  @Test
  void alignmentResult() {
    var seq = new TransformationSequence();
    var r = new AlignmentResult(.75,seq,2,5);
    assertSame(seq, r.getTransform());
    assertEquals(2,r.getRefConformerIndex());
    assertEquals(5,r.getConformerIndex());
    assertNull(r.getSimilarityContributions());
    double[] scores = {1,.5};
    r.setSimilarityContributions(scores);
    assertSame(scores,r.getSimilarityContributions());
    assertEquals(.75,r.getSimilarity());
    for (var x : SimilarityMode.values()) assertSame(x, SimilarityMode.valueOf(x.name()));
    assertThrows(IllegalArgumentException.class, () -> SimilarityMode.valueOf("tanimoto"));
  }

  @Test
  void defaultAlignment() {
    var poses = new ConformerSetGenerator().generateConformerSet(new SmilesParser().parseMolecule("CCCC"));
    assertFalse(poses.isEmpty());
    var ref = poses.get(0).toMolecule();
    var fit = new StereoMolecule(ref);
    new Translation(3,4,-5).apply(fit);
    var other = new StereoMolecule(fit);
    var copy = new StereoMolecule(ref);
    double value = PheSAAlignmentOptimizer.alignTwoMolsInPlace(ref,fit,null);
    assertEquals(PheSAAlignmentOptimizer.alignTwoMolsInPlace(copy,other,.5,null),value,1e-9);
    assertEquals(PIN ? 0.0 : 1.0, value, 1e-12);
    for (int i = 0; i < fit.getAllAtoms(); i++)
      assertEquals(0, fit.getAtomCoordinates(i).distance(other.getAtomCoordinates(i)),1e-8);
  }
}
