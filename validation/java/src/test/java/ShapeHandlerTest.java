import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.descriptor.DescriptorConstants;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class ShapeHandlerTest {
  private static final boolean PIN = true;

  private static StereoMolecule hexane() {
    return new SmilesParser().parseMolecule("CCCCCC");
  }

  private static int count(DescriptorHandlerShape h) {
    var d = h.createDescriptor(hexane());
    assertEquals(d.getVolumes().size(),h.getPreProcessTransformations().size());
    return d.getVolumes().size();
  }

  @Test
  void constructorLimits() {
    for (int max : new int[]{1,2,4}) {
      var h = new DescriptorHandlerShape(max,.25);
      assertEquals(.25,h.getPpWeight());
      assertEquals(max,count(h));
      assertEquals(max,count(new DescriptorHandlerShape(false,max,.5)));
    }
    var generator = new ConformerSetGenerator(4);
    int[] polls = {0};
    generator.setThreadMaster(() -> { polls[0]++; return true; });
    assertTrue(generator.generateConformerSet(hexane()).size()<=1);
    assertTrue(polls[0]>0);
  }

  @Test
  void generatorSettings() {
    var h = new DescriptorHandlerShape(4,.5);
    for (int max : new int[]{1,2,4,1,4}) {
      h.setMaxConfs(max);
      assertEquals(PIN ? 4 : max,count(h));
    }
    int[] polls = {0};
    h.setThreadMaster(() -> { polls[0]++; return true; });
    for (int i=0;i<2;i++) {
      if (i==1) h.setMaxConfs(3);
      int previous = polls[0];
      int actual = count(h);
      assertEquals(!PIN,polls[0]>previous);
      if (PIN) assertEquals(4,actual);
      else assertTrue(actual<=1);
    }
    h.setThreadMaster(null);
    int previous = polls[0];
    assertEquals(PIN ? 4 : 3,count(h));
    assertEquals(previous,polls[0]);
    h.setThreadMaster(() -> { polls[0]++; return false; });
    assertEquals(PIN ? 4 : 3,count(h));
    assertEquals(!PIN,polls[0]>previous);
  }

  @Test
  void handlerState() {
    var h = new DescriptorHandlerShape(.375);
    assertEquals(.375,h.getPpWeight());
    assertEquals(.5,new DescriptorHandlerShape().getPpWeight());
    assertSame(DescriptorConstants.DESCRIPTOR_ShapeAlign,h.getInfo());
    assertEquals("PheSA",h.getInfo().shortName);
    assertEquals("2.1",h.getVersion());
    var pair = new StereoMolecule[]{hexane(),hexane()};
    double[] scores = {.75,1,.5,0};
    h.setPreviousAlignment(pair);
    h.setPreviousPheSAResult(scores);
    assertSame(pair,h.getPreviousAlignment());
    assertSame(scores,h.getPreviousPheSAResult());
    h.init();
    assertArrayEquals(new StereoMolecule[2],h.getPreviousAlignment());
    assertSame(scores,h.getPreviousPheSAResult());
    assertNull(h.decode(new byte[0]));
    String failed = h.encode(DescriptorHandlerShape.FAILED_OBJECT);
    assertSame(DescriptorHandlerShape.FAILED_OBJECT,h.decode(failed.getBytes(StandardCharsets.UTF_8)));
  }

  @Test
  void halfTurnsAndStarts() {
    var m = hexane();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var conf = new Conformer(m);
    var axes = PheSAAlignment.axis.values();
    assertEquals(3,axes.length);
    assertEquals(1,PheSAAlignment.initialTransform(0).length);
    var basic = PheSAAlignment.initialTransform(1);
    var extra = PheSAAlignment.initialTransform(2);
    assertEquals(4,basic.length);
    assertEquals(12,extra.length);
    assertArrayEquals(new double[6],basic[0]);
    for (double[] seed : extra) {
      assertEquals(6,seed.length);
      assertArrayEquals(new double[3],Arrays.copyOfRange(seed,3,6));
    }
    for (int i=0;i<3;i++) {
      var axis = PheSAAlignment.axis.valueOf("XYZ".substring(i,i+1));
      assertSame(axis,axes[i]);
      var p = new Coordinates(1,2,3);
      conf.getCoordinates(4).set(p);
      PheSAAlignment.rotateCoordsAroundAxis180(p,axis);
      PheSAAlignment.rotateMolAroundAxis180(conf,axis);
      var expected = new Coordinates(i==0 ? 1 : -1,i==1 ? 2 : -2,i==2 ? 3 : -3);
      assertEquals(0,p.distance(expected));
      assertEquals(0,conf.getCoordinates(4).distance(expected));
      PheSAAlignment.rotateMolAroundAxis180(conf,axis);
      assertEquals(0,conf.getCoordinates(4).distance(new Coordinates(1,2,3)));
      assertArrayEquals(basic[i+1],extra[i+1]);
      for (int j=0;j<3;j++) {
        assertEquals(i==j ? Math.PI : 0,basic[i+1][j],.002);
        assertEquals(i==j ? Math.PI/2 : 0,extra[i+4][j],.001);
      }
    }
    for (int i=7;i<12;i++) {
      double length=0;
      for (int j=0;j<3;j++) {
        assertEquals(2*Math.PI/(3*Math.sqrt(3)),Math.abs(extra[i][j]),.001);
        length+=extra[i][j]*extra[i][j];
      }
      assertEquals(2*Math.PI/3,Math.sqrt(length),.002);
    }
  }

  @Test
  void selfOverlap() {
    var a = new StereoMolecule();
    a.addAtom(6);
    a.ensureHelperArrays(Molecule.cHelperCIP);
    var b = new StereoMolecule(a);
    b.getAtomCoordinates(b.addAtom(6)).x=6;
    b.ensureHelperArrays(Molecule.cHelperCIP);
    var ref = new MolecularVolume(a);
    var fit = new MolecularVolume(b);
    var p = new SimplePharmacophorePoint(0,new Coordinates(),IPharmacophorePoint.Functionality.DONOR);
    ref.addPharmacophorePoint(new PPGaussian(6,p));
    var comparison = new PheSAAlignment(ref,fit);
    double radius = 1.77f;
    double alpha = 2.41798793102/(radius*radius);
    double factor = Math.pow(Math.PI/(2*alpha),1.5);
    assertEquals(factor,QuickMathCalculator.getInstance().getPrefactor(6,6),1e-12);
    assertEquals(8*factor,comparison.getSelfAtomOverlapRef(),1e-9);
    assertEquals(16*factor,comparison.getSelfAtomOverlapFit(),1e-9);
    assertEquals(8*factor,comparison.getSelfPPOverlapRef(),1e-9);
    assertEquals(0,comparison.getSelfPPOverlapFit());
    var g = new AtomicGaussian(7,6,new Coordinates(1,-2,3));
    assertEquals(alpha,g.calculateWidth());
    assertEquals(Math.sqrt(8),g.calculateHeight(),1e-11);
    var restored = AtomicGaussian.fromString(g.encode());
    assertEquals(7,restored.getAtomId());
    assertEquals(0,g.getCenter().distance(restored.getCenter()),.002);
    restored.decode(new AtomicGaussian(8,6,new Coordinates(-4,3,2)).encode());
    assertEquals(8,restored.getAtomId());
    assertEquals(0,restored.getCenter().distance(new Coordinates(-4,3,2)),.002);
  }
}
