import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.phesa.*;
import org.junit.jupiter.api.Test;

class AtomicTableTest {
  private static final boolean PIN = true;
  private static final int[] ELEMENTS = {1,6,7,8,9,16,17,53,54,55,78,80};
  private static final float[] RADII = {
      1.20f,1.77f,1.66f,1.50f,1.46f,1.89f,1.82f,2.04f,2.06f,3.48f,2.29f,2.45f
  };

  private static Gaussian3D site(int index, double x) {
    return new AtomicGaussian(0, ELEMENTS[index], new Coordinates(x,0,0));
  }

  private static double integral(double a, double b, double d) {
    double k = 2.41798793102;
    return 8 * Math.pow(Math.PI * a*a*b*b / (k * (a*a + b*b)), 1.5)
        * Math.exp(-k * d*d / (a*a + b*b));
  }

  private static void compare(int i, int j, double x) {
    Gaussian3D left = site(i,0), right = site(j,x);
    double expected = integral(RADII[i],RADII[j],x);
    double actual = left.getVolumeOverlap(right);
    assertEquals(expected, actual, 1.27e-5*expected);
    assertEquals(actual, right.getVolumeOverlap(left));
    assertEquals(actual, left.getVolumeOverlap(right,3.2*3.2));
    assertEquals(actual, left.getVolumeOverlap(right,new Coordinates(0,-x,0),3.2*3.2));
    left.setWeight(.25);
    right.setWeight(2);
    assertEquals(.25*actual, left.getVolumeOverlap(right));
    assertEquals(2*actual, right.getVolumeOverlap(left));
  }

  @Test
  void tabulatedRange() {
    for (int i=0; i<8; i++)
      for (int j=0; j<8; j++)
        for (int step=0; step<=63; step++)
          compare(i,j,step*.05);
    Gaussian3D a = site(1,0);
    assertEquals(0, a.getVolumeOverlap(site(1,3.2)));
    assertEquals(0, a.getVolumeOverlap(site(1,1.5),2.25));
    assertTrue(a.getVolumeOverlap(site(1,1.5),Math.nextUp(2.25))>0);
  }

  @Test
  void lookupBoundaries() throws Exception {
    for (int i=8; i<ELEMENTS.length; i++) {
      for (int j=0; j<ELEMENTS.length; j++) {
        Gaussian3D a = site(i,0), b = site(j,1);
        if (PIN) {
          assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.getVolumeOverlap(b));
          assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.getVolumeOverlap(a));
        } else {
          for (int step=0; step<=63; step++) compare(i,j,step*.05);
        }
      }
    }
    for (String s : new String[]{"[Xe]","C[Hg]C","[Pt](Cl)(Cl)(N)N","[Cs+].[Cl-]"}) {
      StereoMolecule m = new StereoMolecule();
      new SmilesParser().parse(m,s);
      var v = new MolecularVolume(m);
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class,v::getSelfAtomOverlap);
      else {
        double expected = 0;
        for (var a:v.getAtomicGaussians())
          for (var b:v.getAtomicGaussians())
            if (a.getCenter().distance(b.getCenter())<3.2)
              expected += integral(radius(a),radius(b),a.getCenter().distance(b.getCenter()));
        assertEquals(expected,v.getSelfAtomOverlap(),1.27e-5*expected);
      }
    }
    Gaussian3D a = site(1,0), b = site(1,6);
    assertEquals(0,a.getVolumeOverlap(b));
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.getVolumeOverlap(b,49));
    else {
      double expected = integral(RADII[1],RADII[1],6);
      assertEquals(expected,a.getVolumeOverlap(b,49),1e-11*expected);
      for (double c:new double[]{-9.99,-10,-250,-1e9})
        assertEquals(Math.exp(c), QuickMathCalculator.getInstance().quickExp(c));
    }
  }

  private static double radius(Gaussian3D g) {
    for (int i=0;i<ELEMENTS.length;i++)
      if (ELEMENTS[i]==g.getAtomicNo()) return RADII[i];
    throw new AssertionError(g.getAtomicNo());
  }

  @Test
  void atomicState() {
    Gaussian3D a = site(1,2);
    a.setAtomicNo(8);
    a.setWeight(.75);
    a.setAtomId(2);
    a.updateAtomIndeces(new int[]{1,2,0});
    var c = new Coordinates(-4,2,0.5);
    a.updateCoordinates(new Coordinates[]{c});
    c.x=100;
    var copy = AtomicGaussian.fromString(a.encode());
    for (Gaussian3D b:new Gaussian3D[]{a,copy}) {
      assertEquals(0,b.getAtomId());
      assertEquals(8,b.getAtomicNo());
      assertEquals(.75,b.getWeight());
      double origin = -4 - 6e-6, step = (6 + 12e-6) / 8192;
      for (int i=0; i<3; i++) {
        double value = new double[]{-4,2,.5}[i];
        double quantized = origin + step * Math.floor((value-origin)/step);
        double actual = i==0 ? b.getCenter().x : i==1 ? b.getCenter().y : b.getCenter().z;
        assertEquals(b==a ? value : quantized,actual,1e-12);
      }
      assertEquals(Math.PI*4.5,b.getVolume(),1e-12);
      assertEquals(b.calculateVolume(),b.getVolume());
      assertEquals(b.calculateHeight(),b.getHeight());
      assertEquals(b.calculateWidth(),b.getWidth());
    }
    copy.setCenter(new Coordinates());
    assertEquals(-4,a.getCenter().x);
  }
}
