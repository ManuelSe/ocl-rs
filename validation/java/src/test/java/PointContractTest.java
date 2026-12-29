import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesa.ShapeVolume;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import java.nio.ByteBuffer;
import java.util.*;
import org.junit.jupiter.api.Test;

class PointContractTest {
  private static final boolean OLD_DECODER = true; // shape-002
  private static final boolean NULL_LIPO = true; // ppoint-003
  private static final double[][] TURN = {{0,1,0},{-1,0,0},{0,0,1}};

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[]{x,y,z},new double[]{c.x,c.y,c.z},2e-14);
  }

  private static StereoMolecule ring(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    for (int i=0;i<6;i++) {
      double t = i*Math.PI/3;
      m.getAtomCoordinates(i).set(2+1.4*Math.cos(t),-3+1.4*Math.sin(t),4);
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void aromaticCenter() {
    var m = ring("c1ccccc1");
    var found = PharmacophoreCalculator.getPharmacophorePoints(m);
    assertEquals(1, found.size());
    var p = assertInstanceOf(AromRingPoint.class,found.getFirst());
    xyz(p.getCenter(),2,-3,4);
    assertEquals(6,p.getFunctionalityIndex());
    assertArrayEquals(new int[]{0,1,2,3,4,5},Arrays.stream(p.getAtomIndices()).sorted().toArray());
    assertTrue(PharmacophoreCalculator.getPharmacophorePoints(ring("C1CCCCC1")).isEmpty());
    var q = AromRingPoint.fromString("r 3 3 4 5 0 1 2",m);
    assertEquals(1,p.getSimilarity(q));
    assertEquals("r 3 3 4 5 0 1 2",q.encode());
    var copy = new AromRingPoint(q);
    var frozen = copy.copyPharmacophorePoint();
    copy.setCenterID(4);
    copy.updateAtomIndices(new int[]{5,4,3,2,1,0});
    assertEquals(1,copy.getCenterID());
    assertEquals("r 1 2 1 0 5 4 3",copy.encode());
    m.getAtomCoordinates(2).z += .6;
    copy.updateCoordinates(m.getAtomCoordinates());
    xyz(copy.getCenter(),2,-3,4.1);
    xyz(frozen.getCenter(),2,-3,4);
    assertEquals(q.encode(),frozen.encode());
    assertEquals(3,q.getCenterID());
  }

  @Test
  void aliphaticGroup() {
    var m = ring("C1CCCCC1");
    var p = new AliphaticPoint(m,1,List.of(0,1,2));
    var copy = new AliphaticPoint(p);
    var frozen = copy.copyPharmacophorePoint();
    copy.setCenterID(2);
    copy.updateAtomIndices(new int[]{3,4,5,0,1,2});
    assertEquals(5,copy.getCenterID());
    assertArrayEquals(new int[]{3,4,5},copy.getAtomIndices());
    copy.updateCoordinates(m.getAtomCoordinates());
    double dx = 1.4/3, dy = 1.4/Math.sqrt(3);
    xyz(copy.getCenter(),2-dx,-3-dy,4);
    xyz(frozen.getCenter(),2+dx,-3+dy,4);
    assertArrayEquals(new int[]{0,1,2},p.getAtomIndices());
    assertEquals(1,p.getCenterID());
    assertEquals(5,copy.getFunctionalityIndex());
    assertEquals(1,p.getSimilarity(copy));
  }

  @Test
  void noOrientation() {
    var m = ring("c1ccccc1");
    var a = new AromRingPoint(m,0,List.of(0,1,2,3,4,5));
    var l = new AliphaticPoint(ring("C1CCCCC1"),1,List.of(1,2));
    var s = new SimplePharmacophorePoint(-1,new Coordinates(),Functionality.AROM_RING);
    var c = new ChargePoint(new SmilesParser().parseMolecule("[Na+]"),0,List.of(),1);
    c.setCenterID(0);
    assertArrayEquals(new int[]{0},c.getAtomIndices());
    assertEquals(0,a.getSimilarity(l));
    assertEquals(1,s.getSimilarity(a));
    assertEquals(0,s.getSimilarity(l));
    var back = new Coordinates(-1,0,0);
    a.setDirectionality(back);
    l.setDirectionality(back);
    s.setDirectionality(back);
    c.setDirectionality(back);
    for (var d : List.of(a.getDirectionality(),l.getDirectionality(),s.getDirectionality(),
            c.getDirectionality(),a.getRotatedDirectionality(TURN,.5),
            s.getRotatedDirectionality(TURN,.5),c.getRotatedDirectionality(TURN,.5)))
      xyz(d,1,0,0);
    var dir = l.getRotatedDirectionality(TURN,.5);
    if (NULL_LIPO) assertNull(dir);
    else xyz(dir,1,0,0);
    assertEquals(1,a.getVectorSimilarity(l));
    assertEquals(1,a.getVectorSimilarity(l,back));
    assertEquals(1,l.getVectorSimilarity(a));
    assertEquals(1,l.getVectorSimilarity(a,back));
    assertEquals(1,c.getVectorSimilarity(a));
    assertEquals(1,c.getVectorSimilarity(a,back));
    assertEquals(1,s.getVectorSimilarity(l,back));
    double[] grad = new double[18], positions = new double[18];
    Arrays.fill(grad,13);
    var before = grad.clone();
    a.getDirectionalityDerivativeCartesian(grad,positions,back,.8);
    l.getDirectionalityDerivativeCartesian(grad,positions,back,.8);
    c.getDirectionalityDerivativeCartesian(grad,positions,back,.8);
    s.getDirectionalityDerivativeCartesian(grad,positions,back,.8);
    assertArrayEquals(before,grad);
  }

  @Test
  void receptorRecords() {
    int[] ids = {0,1,2,3,6,7};
    var types = Functionality.values();
    assertEquals(ids.length,types.length);
    var buffer = ByteBuffer.allocate(24).putDouble(-2.25).putDouble(.125).putDouble(13);
    var payload = Base64.getEncoder().encodeToString(buffer.array());
    for (int i=0;i<ids.length;i++) {
      var type = Functionality.valueOf(types[i].name());
      var p = new SimplePharmacophorePoint(-1,new Coordinates(-2.25,.125,13),type);
      String text = "s -1 " + payload + " " + ids[i];
      assertEquals(text,p.encode());
      var copy = new SimplePharmacophorePoint(p);
      var frozen = copy.copyPharmacophorePoint();
      copy.setCenterID(1);
      copy.updateAtomIndices(new int[]{1,0});
      assertEquals(0,copy.getCenterID());
      assertArrayEquals(new int[]{0},copy.getAtomIndices());
      var moved = new Coordinates(2,3,4);
      copy.updateCoordinates(new Coordinates[]{moved,new Coordinates()});
      moved.x = -9;
      xyz(copy.getCenter(),2,3,4);
      assertEquals(text,frozen.encode());
      assertEquals(text,p.encode());
      assertEquals(text,SimplePharmacophorePoint.decode(text).encode());
      var v = new ShapeVolume();
      v.addPharmacophorePoint(new PPGaussian(6,p));
      var restored = ShapeVolume.decode(v.encode()).getPPGaussians().getFirst();
      for (var q : List.of(SimplePharmacophorePoint.fromString(text,null),
                           restored.getPharmacophorePoint())) {
        if (OLD_DECODER) {
          assertNull(q.getCenter());
          assertEquals(0,q.getCenterID());
          assertThrows(NullPointerException.class,q::getFunctionalityIndex);
        } else {
          assertEquals(-1,q.getCenterID());
          assertEquals(ids[i],q.getFunctionalityIndex());
          assertEquals(text,q.encode());
        }
      }
    }
  }

  @Test
  void donorEndpoints() {
    var m = new StereoMolecule();
    for (int z : new int[]{6,8,1}) m.addAtom(z);
    m.addBond(0,1);
    m.addBond(1,2);
    m.getAtomCoordinates(0).set(-1,0,0);
    m.getAtomCoordinates(1).set(0,0,0);
    m.getAtomCoordinates(2).set(.6,.8,0);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var donor = PharmacophoreCalculator.getPharmacophorePoints(m).stream()
        .filter(DonorPoint.class::isInstance).map(DonorPoint.class::cast).findFirst().orElseThrow();
    assertEquals(1,donor.getFunctionalityIndex());
    assertArrayEquals(new int[]{1,2},donor.getAtomIndices());
    var copy = new DonorPoint(donor);
    var frozen = copy.copyPharmacophorePoint();
    assertEquals(1,copy.getSimilarity(donor));
    assertEquals(0,copy.getSimilarity(new SimplePharmacophorePoint(-1,new Coordinates(),Functionality.ACCEPTOR)));
    xyz(copy.getRotatedDirectionality(TURN,.5),-.4,.3,0);
    copy.setDirectionality(new Coordinates(0,0,1));
    xyz(copy.getDirectionality(),0,0,1);
    copy.setCenterID(0);
    copy.updateAtomIndices(new int[]{1,2,0});
    assertArrayEquals(new int[]{2,1},copy.getAtomIndices());
    copy.updateCoordinates(m.getAtomCoordinates());
    xyz(copy.getCenter(),0,0,0);
    xyz(copy.getDirectionality(),-.6,-.8,0);
    xyz(frozen.getDirectionality(),.6,.8,0);
    assertEquals(donor.encode(),frozen.encode());
    // A unit bond and a transverse probe give the same raw and normalized differential.
    double[] g = {7,8,9,0,0,0,0,0,0};
    donor.getDirectionalityDerivativeCartesian(g,new double[]{-1,0,0,0,0,0,.6,.8,0},
                                              new Coordinates(0,0,1),.75);
    assertArrayEquals(new double[]{7,8,9,0,0,-.25,0,0,.25},g,1e-15);
  }
}
