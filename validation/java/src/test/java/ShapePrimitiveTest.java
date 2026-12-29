import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.transformation.Translation;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.PPTriangle;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ShapePrimitiveTest {
  private static class Unit extends Gaussian3D {
    Unit() {
      super();
    }

    Unit(Coordinates p) {
      super(4, 6, p, .25);
    }

    Unit(Gaussian3D g) {
      super(g);
    }

    public double calculateHeight() {
      return 1;
    }

    public double calculateWidth() {
      return 2;
    }

    public String encode() {
      throw new UnsupportedOperationException();
    }
  }

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, 1e-12);
  }

  private static StereoMolecule methanol() {
    var m = new SmilesParser().parseMolecule("CO");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(1, 0, 0);
    return m;
  }

  @Test
  void gaussianCopy() {
    var blank = new PheSAMolecule();
    assertEquals(0, blank.getMolecule().getAllAtoms());
    assertTrue(blank.getVolumes().isEmpty());
    Gaussian3D initial = new Unit();
    initial.setCenter(new Coordinates(1, 2, 3));
    initial.transform(new Translation(-1, -2, -3));
    xyz(initial.getCenter(), 0, 0, 0);
    var model = new Unit(new Coordinates(2, 3, -1));
    Gaussian3D copy = new Unit(model);
    copy.transform(new Translation(1, -3, 1));
    xyz(copy.getCenter(), 3, 0, 0);
    xyz(model.getCenter(), 2, 3, -1);
    assertEquals(.25, copy.getWeight());
    assertEquals(2, copy.getWidth());
    assertEquals(1, copy.getHeight());
    assertEquals(4, copy.getAtomId());
    assertEquals(6, copy.getAtomicNo());
    var g = new AtomicGaussian(0, 6, new Coordinates(2, 3, -1));
    var clone = new AtomicGaussian(g);
    clone.getCenter().z = 7;
    xyz(g.getCenter(), 2, 3, -1);
    var v = new ShapeVolume();
    v.setAtomicGaussians(List.of(clone));
    xyz(v.getAtomicGaussians().get(0).getCenter(), 2, 3, 7);
  }

  @Test
  void volumeRecord() {
    var m = methanol();
    var volume =
        new VolumeGaussian(
            1, 8, m.getAtomCoordinates(1), new Coordinates(.25, -.5, 1), VolumeGaussian.EXCLUSION);
    var copy = new VolumeGaussian(volume);
    copy.getReferenceVector().x = 42;
    xyz(volume.getReferenceVector(), 1, 0, 0);
    m.getAtomCoordinates(1).set(4, 5, 6);
    copy.decode(volume.encode(), m);
    assertEquals(1, copy.getAtomId());
    assertEquals(8, copy.getAtomicNo());
    assertEquals(-1, copy.getRole());
    xyz(copy.getReferenceVector(), 4, 5, 6);
    assertEquals(0, copy.getCenter().distance(new Coordinates(4.25, 4.5, 7)), .001);
  }

  @Test
  void acceptorRoundTrip() {
    var m = methanol();
    var a = new AcceptorPoint(m, 1, List.of(0), 23);
    var b = new AcceptorPoint(a);
    var c = a.copyPharmacophorePoint();
    var restored = AcceptorPoint.fromString(a.encode(), m);
    for (var p : List.of(b, c, restored)) {
      assertEquals(1, p.getCenterID());
      xyz(p.getCenter(), 1, 0, 0);
      xyz(p.getDirectionality(), 1, 0, 0);
      assertNotSame(a.getCenter(), p.getCenter());
    }
    b.setCenterID(0);
    b.setDirectionality(new Coordinates(0, -1, 0));
    assertEquals(0, b.getCenterID());
    xyz(b.getDirectionality(), 0, -1, 0);
    assertEquals(1, a.getCenterID());
    xyz(a.getDirectionality(), 1, 0, 0);
    var g = new PPGaussian(6, a);
    g.setWeight(.625);
    var out = new PPGaussian(8, restored);
    out.decode(g.encode(), m);
    assertEquals(.625, out.getWeight());
    assertEquals(6, out.getAtomicNo());
    assertEquals(1, out.getAtomId());
    assertEquals(23, ((AcceptorPoint) out.getPharmacophorePoint()).getInteractionClass());
    assertEquals(Math.sqrt(8), out.calculateHeight(), 1e-10);
    assertEquals(2.41798793102 / (1.77f * (double) 1.77f), out.calculateWidth(), 1e-12);
    var v = new ShapeVolume();
    v.setPPGaussians(List.of(out));
    assertEquals(1, v.getPPGaussians().size());
    xyz(v.getPPGaussians().get(0).getCenter(), 1, 0, 0);
  }

  @Test
  void exitVector() {
    var m = methanol();
    m.setAtomCustomLabel(1, "7");
    var p = new ExitVectorPoint(m, 0, 1);
    assertEquals(0, p.getCenterID());
    double[] g = new double[6];
    p.getDirectionalityDerivativeCartesian(
        g, new double[] {0, 0, 0, 1, 0, 0}, new Coordinates(0, 1, 0), .75);
    assertArrayEquals(new double[] {0, -.25, 0, 0, .25, 0}, g, 1e-12);
    p.setDirectionality(new Coordinates(0, 0, 1));
    xyz(p.getDirectionality(), 0, 0, 1);
    p.setCenterID(2);
    assertEquals(2, p.getCenterID());
    assertEquals(7, p.getConnectionID());
  }

  @Test
  void featureTriangle() {
    var f = IPharmacophorePoint.Functionality.DONOR;
    var a = new SimplePharmacophorePoint(0, new Coordinates(0, 0, 0), f);
    var b = new SimplePharmacophorePoint(1, new Coordinates(3, 0, 0), f);
    var c = new SimplePharmacophorePoint(2, new Coordinates(0, 4, 0), f);
    var t = new PPTriangle(b, c, a, 5, 3, 4, new Coordinates(1, 4. / 3, 0));
    assertArrayEquals(new double[] {3, 4, 5}, t.getEdgeLengths());
    xyz(b.getCenter(), 3, 0, 0);
  }
}
