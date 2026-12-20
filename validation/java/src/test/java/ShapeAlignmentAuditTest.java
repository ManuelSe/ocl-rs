import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.SimilarityMode;
import com.actelion.research.chem.alignment3d.transformation.TransformationSequence;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesaflex.FlexibleShapeAlignment;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class ShapeAlignmentAuditTest {
  // All carbon angles tetrahedral. Even carbons continue along +x.
  private static StereoMolecule alcohol(int n, boolean gauche) {
    var m = new SmilesParser().parseMolecule("O" + "C".repeat(n));
    double a = Math.sqrt(8.0)/3;
    m.getAtomCoordinates(0).set(0,0,0);
    m.getAtomCoordinates(1).set(1.43,0,0);
    for (int i = 2; i <= n; i++) {
      var dir = i%2 == 0 ? new Coordinates(1.0/3,a,0) : new Coordinates(1,0,0);
      m.getAtomCoordinates(i).set(m.getAtomCoordinates(i-1).addC(dir.scaleC(1.53)));
    }
    hydrogen(m, 0, new Coordinates(-0.32,-0.9,0.1));
    for (int i = 1; i <= n; i++) {
      int s = i%2 == 0 ? -1 : 1;
      for (int z : new int[]{-1,1})
        hydrogen(m, i, new Coordinates(s/3.0, -s*a/2, z*Math.sqrt(2.0/3)).scale(1.09));
      if (i == n) hydrogen(m, i, (s < 0 ? new Coordinates(1,0,0) : new Coordinates(1.0/3,a,0)).scale(1.09));
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    if (gauche) {
      assertEquals(4,n);
      double y = m.getAtomY(3);
      for (int i = 0; i < m.getAllAtoms(); i++) {
        if (i != 4 && !((m.getBond(3,i) >= 0 || m.getBond(4,i) >= 0) && m.getAtomicNo(i) == 1)) continue;
        var p = m.getAtomCoordinates(i);
        double r = Math.sqrt(3)/2;
        p.set(p.x, y - (p.y-y)/2 - r*p.z, r*(p.y-y) - p.z/2);
      }
    }
    assertEquals(3*n+3, m.getAllAtoms());
    return m;
  }

  private static void hydrogen(StereoMolecule m, int center, Coordinates offset) {
    int h = m.addAtom(1);
    m.addBond(center,h,Molecule.cBondTypeSingle);
    m.getAtomCoordinates(h).set(m.getAtomCoordinates(center).addC(offset));
  }

  private static double[] pose(StereoMolecule ref, StereoMolecule fit, SimilarityMode mode, double weight) {
    return new PheSAAlignment(ref, fit, weight).findAlignment(
        new double[1][6], new TransformationSequence(), false, mode);
  }

  private static double[] xyz(StereoMolecule m) {
    double[] v = new double[3*m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      v[3*i] = m.getAtomX(i);
      v[3*i+1] = m.getAtomY(i);
      v[3*i+2] = m.getAtomZ(i);
    }
    return v;
  }

  // Integrate each pair of unweighted Gaussian densities by completing the square.
  private static double alpha(int z) {
    double r = switch(z) {
      case 6 -> 1.77f;
      case 8 -> 1.50f;
      default -> throw new IllegalArgumentException();
    };
    return 2.41798793102 / (r*r);
  }

  private static double overlap(StereoMolecule a, StereoMolecule b) {
    double sum = 0;
    for (int i = 0; i < a.getAllAtoms(); i++)
      for (int j = 0; j < b.getAllAtoms(); j++) {
        if (a.getAtomicNo(i) == 1 || b.getAtomicNo(j) == 1) continue;
        double x = alpha(a.getAtomicNo(i)), y = alpha(b.getAtomicNo(j));
        double d = a.getAtomCoordinates(i).distance(b.getAtomCoordinates(j));
        if (d < 3.2)
          sum += 8*Math.pow(Math.PI/(x+y), 1.5)*Math.exp(-x*y*d*d/(x+y));
      }
    return sum;
  }

  private static double shape(StereoMolecule a, StereoMolecule b, SimilarityMode mode) {
    double aa = overlap(a,a), bb = overlap(b,b), ab = overlap(a,b);
    return ab / switch (mode) {
      case TANIMOTO -> aa+bb-ab;
      case TVERSKY -> 0.05*aa + 0.95*bb;
      case REFTVERSKY -> 0.95*aa + 0.05*bb;
    };
  }

  private static void center(StereoMolecule m) {
    var mean = new Coordinates();
    for (int i = 0; i < m.getAtoms(); i++) mean.add(m.getAtomCoordinates(i));
    mean.scale(1.0/m.getAtoms());
    m.translate(-mean.x,-mean.y,-mean.z);
  }

  private static void contributions(double[] r, double weight) {
    assertEquals(4, r.length);
    assertTrue(Arrays.stream(r).allMatch(Double::isFinite));
    assertEquals(weight*r[1] + (1-weight)*r[2], r[0], 1e-12);
    assertEquals(0, r[3], 1e-12);
  }

  @Test
  void centeredGaussianControl() {
    var a = alcohol(4,false);
    var b = alcohol(2,false);
    center(a);
    center(b);
    for (var mode : SimilarityMode.values()) {
      var r = pose(a,b,mode,0.25);
      contributions(r,0.25);
      assertEquals(shape(a,b,mode), r[2], 5e-5);
      assertEquals(r[2], pose(a,b,mode,0.0)[0], 1e-12);
      assertEquals(r[1], pose(a,b,mode,1.0)[0], 1e-12);
    }
    assertTrue(shape(a,b,SimilarityMode.TVERSKY) > shape(a,b,SimilarityMode.REFTVERSKY));
    assertEquals(pose(a,b,SimilarityMode.TVERSKY,0)[0],
        pose(b,a,SimilarityMode.REFTVERSKY,0)[0], 1e-12);
    b.translate(12,0,0);
    assertEquals(0, shape(a,b,SimilarityMode.TANIMOTO));
    assertEquals(0, new MolecularVolume(a).getTotalAtomOverlap(new double[6],new MolecularVolume(b))[0]);
  }

  @Test
  void flexibleOrderDiscrepancy() {
    for (var mode : new SimilarityMode[]{SimilarityMode.TVERSKY, SimilarityMode.REFTVERSKY}) {
      var ref = alcohol(4,false);
      var fit = alcohol(2,false);
      double[] before = xyz(ref);
      var alignment = new FlexibleShapeAlignment(ref,fit);
      alignment.getSettings().setSimMode(mode);
      double[] result = alignment.align();
      contributions(result,0.5);
      assertArrayEquals(before,xyz(ref));
      double[] forward = pose(ref,fit,mode,0.5);
      double[] reverse = pose(fit,ref,mode,0.5);
      assertNotEquals(forward[2],reverse[2],0.05);
      assertArrayEquals(reverse,result,1e-12);
    }
  }

  @Test
  void flexibleTorsionControl() {
    var ref = alcohol(4,false);
    var fit = alcohol(4,true);
    double[] fixed = xyz(ref);
    String graph = fit.getIDCode();
    double initial = shape(ref,fit,SimilarityMode.TANIMOTO);
    assertTrue(fit.getAtomCoordinates(1).distance(fit.getAtomCoordinates(4)) < 3.3);
    double[] result = new FlexibleShapeAlignment(ref,fit).align();
    contributions(result,0.5);
    assertArrayEquals(fixed,xyz(ref));
    assertEquals(graph,fit.getIDCode());
    assertTrue(fit.getAtomCoordinates(1).distance(fit.getAtomCoordinates(4)) > 3.7);
    assertTrue(shape(ref,fit,SimilarityMode.TANIMOTO) > initial + 0.1);
    var again = alcohol(4,true);
    assertArrayEquals(result,new FlexibleShapeAlignment(ref,again).align(),1e-10);
    assertArrayEquals(xyz(fit),xyz(again),1e-10);
  }

  private static void fixedInput(DescriptorHandlerShape handler) {
    var input = alcohol(4,true);
    double[] snapshot = xyz(input);
    assertEquals(1,handler.createDescriptor(input).getVolumes().size());
    assertArrayEquals(snapshot,xyz(input));
    var flat = new SmilesParser().parseMolecule("OCCCC");
    assertTrue(handler.calculationFailed(handler.createDescriptor(flat)));
  }

  @Test
  void singlePoseControl() {
    fixedInput(new DescriptorHandlerShapeOneConf());
    fixedInput(new DescriptorHandlerShapeOneConf(10,0.25));
    fixedInput(new DescriptorHandlerShape(true,0.25));
  }

  @Test
  void singlePoseDiscrepancy() {
    var h = new DescriptorHandlerShapeOneConf(0.25);
    assertTrue(h.createDescriptor(alcohol(4,true)).getVolumes().size() > 1);
    var flat = new SmilesParser().parseMolecule("OCCCC");
    assertFalse(h.calculationFailed(h.createDescriptor(flat)));
  }

  private static void similarity(DescriptorHandlerShape h, double weight) {
    var ref = h.createDescriptor(alcohol(4,false));
    var fit = h.createDescriptor(alcohol(2,false));
    float total = h.getSimilarity(ref,fit);
    double[] parts = h.getPreviousPheSAResult();
    assertEquals(total,(float)parts[0]);
    assertNotEquals(parts[1],parts[2],0.05);
    contributions(parts,weight);
    assertEquals(weight,h.getPhesaSetting().getPpWeight());
    var pair = h.getPreviousAlignment();
    assertEquals(5,pair[0].getAtoms());
    assertEquals(3,pair[1].getAtoms());
  }

  @Test
  void explicitWeightControl() {
    var h = new DescriptorHandlerShape(true);
    similarity(h,0.5);
    h.getPhesaSetting().setPpWeight(0.25);
    similarity(h,0.25);
    h.setFlexible(true);
    similarity(h,0.25);
  }

  @Test
  void constructorWeightDiscrepancy() {
    var h = new DescriptorHandlerShape(true,0.25);
    assertEquals(0.25,h.getPpWeight());
    similarity(h,0.5);
  }

  @Test
  void rigidCenterDiscrepancy() {
    var ref = alcohol(4,true);
    var fit = alcohol(4,true);
    var alignment = new PheSAAlignment(ref,fit);
    var vol = alignment.getMolGauss();
    var atom = new Coordinates(vol.getAtomicGaussians().getFirst().getCenter());
    var point = new Coordinates(vol.getPPGaussians().getFirst().getCenter());
    double[] score = alignment.findAlignment(new double[1][6],new TransformationSequence(),false);
    double atomShift = atom.distance(vol.getAtomicGaussians().getFirst().getCenter());
    double pointShift = point.distance(vol.getPPGaussians().getFirst().getCenter());
    assertTrue(atomShift > 1);
    assertEquals(atomShift, pointShift, 1e-12);
    assertTrue(score[0] < 0.9);

    // Rotations about a nonzero pivot must be reproduced by the returned sequence.
    var move = new TransformationSequence();
    var rotated = new StereoMolecule(fit);
    rotated.ensureHelperArrays(Molecule.cHelperNeighbours);
    var transform = new double[][]{{0,0,0.45,0.2,-0.1,0.3}};
    var r = new PheSAAlignment(ref,fit,0.0).findAlignment(transform,move,false);
    move.apply(rotated);
    assertNotEquals(shape(ref,rotated,SimilarityMode.TANIMOTO),r[2],0.05);

    double[] fixed = xyz(ref);
    for (int i = 0; i < fit.getAllAtoms(); i++) {
      var p = fit.getAtomCoordinates(i);
      p.set(8-p.y,p.x-4,p.z+3);
    }
    assertTrue(shape(ref,fit,SimilarityMode.TANIMOTO) < 0.1);
    double best = PheSAAlignmentOptimizer.alignTwoMolsInPlace(ref,fit,null);
    assertArrayEquals(fixed,xyz(ref));
    assertEquals(1,best,1e-5);
    assertTrue(shape(ref,fit,SimilarityMode.TANIMOTO) < best - 0.005);
    for (int i = 0; i < ref.getAllAtoms(); i++) {
      double error = fit.getAtomCoordinates(i).distance(ref.getAtomCoordinates(i));
      assertTrue(error > 0.1);
    }
  }
}
