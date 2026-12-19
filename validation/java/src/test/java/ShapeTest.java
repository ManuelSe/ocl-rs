import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.transformation.TransformationSequence;
import com.actelion.research.chem.docking.receptorpharmacophore.NegativeReceptorImage;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import com.google.gson.JsonParser;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Set;
import java.util.TreeSet;
import org.junit.jupiter.api.Test;

class ShapeTest {
  private static AtomicGaussian carbon(int id, double x, double y, double z) {
    return new AtomicGaussian(id, 6, new Coordinates(x, y, z));
  }

  @Test
  void independentProductIntegral() throws Exception {
    var spec = JsonParser.parseString(Files.readString(Path.of("../shape/overlap.json"))).getAsJsonObject();
    assertEquals("8b796f0e9e24d0e216baf42419806ed62f863ccf", spec.get("pin").getAsString());
    assertEquals("angstrom", spec.get("units").getAsString());
    var seen = new TreeSet<String>();
    double alpha = 2.41798793102 / Math.pow(1.77f, 2);
    double integral = 8 * Math.pow(Math.PI / (2 * alpha), 1.5);
    for (var item : spec.getAsJsonArray("cases")) {
      var pair = item.getAsJsonObject();
      String id = pair.get("id").getAsString();
      assertTrue(seen.add(id));
      double d = pair.get("distance").getAsDouble();
      assertTrue(Double.isFinite(d) && d >= 0);
      assertEquals(d < 3.2, pair.get("nonzero").getAsBoolean());
      double expected = d < 3.2 ? integral * Math.exp(-alpha*d*d/2) : 0;
      var a = carbon(0, 0, 0, 0);
      var b = carbon(1, d, 0, 0);
      double result = a.getVolumeOverlap(b);
      assertEquals(expected, result, expected * 1.27e-5, id);
      assertEquals(result, b.getVolumeOverlap(a));
      assertEquals(result, carbon(0, 3, 0, -1).getVolumeOverlap(carbon(1, 3, -d, -1)));
    }
    assertEquals(Set.of("coincident","interior","inside","threshold","outside"), seen);
  }

  private static ShapeVolume volume(double x, boolean polar) {
    var v = new ShapeVolume();
    v.addAtomVolume(carbon(0, x, 0, 0));
    if (polar) {
      var p = new SimplePharmacophorePoint(0, new Coordinates(x, 0, 0), Functionality.DONOR);
      v.addPharmacophorePoint(new PPGaussian(6, p));
    }
    return v;
  }

  private static double[] score(ShapeVolume ref, ShapeVolume fit, double shift) {
    return new PheSAAlignment(ref, fit, 0.0).findAlignment(
        new double[][] {{0,0,0,shift,0,0}}, new TransformationSequence(), false);
  }

  @Test
  void encodedVolumeAndFixedPose() {
    var a = volume(0, true);
    var b = volume(0, true);
    var shape = volume(1,false);
    var decoded = ShapeVolume.decode(shape.encode());
    assertEquals(1, decoded.getAtomicGaussians().size());
    var atom = decoded.getAtomicGaussians().getFirst();
    assertEquals(6, atom.getAtomicNo());
    assertEquals(0, atom.getAtomId());
    assertTrue(atom.getCenter().distance(new Coordinates(1,0,0)) < 2.0/8192);
    assertTrue(decoded.getPPGaussians().isEmpty());
    assertArrayEquals(new double[] {1,1,1,0}, score(a, b, 0), 1e-12);
    double displaced = score(a, b, 1)[0];
    assertTrue(displaced > 0 && displaced < 1);
    assertEquals(displaced, score(b, a, -1)[0], 1e-12);
    assertThrows(NumberFormatException.class, () -> ShapeVolume.decode("x  0"));
  }

  @Test
  void simplePointDecodeDiscrepancy() {
    var b = volume(1,true);
    var original = b.getPPGaussians().getFirst().getPharmacophorePoint();
    var direct = SimplePharmacophorePoint.decode(original.encode());
    assertEquals(Functionality.DONOR.getIndex(), direct.getFunctionalityIndex());
    assertEquals(0, direct.getCenter().distance(new Coordinates(1,0,0)));
    assertEquals(original.encode(), direct.encode());
    var decoded = ShapeVolume.decode(b.encode());
    assertEquals(1, decoded.getPPGaussians().size());
    var p = decoded.getPPGaussians().getFirst().getPharmacophorePoint();
    assertNull(p.getCenter(), "Review unexpected upstream fix");
    assertThrows(NullPointerException.class, p::getFunctionalityIndex);
    assertThrows(NullPointerException.class, decoded::encode);
  }

  @Test
  void emptyPointIdentityDiscrepancy() {
    var a = volume(0, false);
    var b = volume(0, false);
    double overlap = a.getTotalAtomOverlap(new double[6], b)[0];
    assertTrue(overlap > 0);
    assertEquals(1, overlap / (a.getSelfAtomOverlap() + b.getSelfAtomOverlap() - overlap), 1e-12);
    assertArrayEquals(new double[4], score(a,b,0), "Review unexpected upstream fix");
    assertEquals(1, score(volume(0,true), b, 0)[0], 1e-12);
    assertEquals(0, score(b, volume(0,true), 0)[0]);
  }

  private static void atom(StereoMolecule m, int z, double x, double y, double h) {
    m.getAtomCoordinates(m.addAtom(z)).set(x,y,h);
  }

  @Test
  void donorDirectionFollowsExplicitHydrogen() {
    var m = new StereoMolecule();
    atom(m,6,-1,0,0);
    atom(m,8,0,0,0);
    atom(m,1,0,0,1);
    m.addBond(0,1);
    m.addBond(1,2);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var points = PharmacophoreCalculator.getPharmacophorePoints(m);
    var donors = points.stream().filter(DonorPoint.class::isInstance).toList();
    assertEquals(1, donors.size());
    assertTrue(points.stream().anyMatch(AcceptorPoint.class::isInstance));
    var donor = donors.getFirst();
    assertEquals(Functionality.DONOR.getIndex(), donor.getFunctionalityIndex());
    assertEquals(0, donor.getDirectionality().distance(new Coordinates(0,0,1)));
    m.getAtomCoordinates(2).set(0,-1,0);
    donor.updateCoordinates(m.getAtomCoordinates());
    assertEquals(0, donor.getDirectionality().distance(new Coordinates(0,-1,0)));
    assertEquals(0, donor.getCenter().distance(m.getAtomCoordinates(2)));
  }

  private static ShapeVolume image(int offset) {
    var ligand = new StereoMolecule();
    atom(ligand,6,0,0,0);
    ligand.ensureHelperArrays(Molecule.cHelperCIP);
    var receptor = new StereoMolecule();
    for (int x=-4;x<=4;x+=2)
      for (int y=-4;y<=4;y+=2)
        for (int z=-4;z<=4;z+=2)
          if (Math.max(Math.abs(x),Math.max(Math.abs(y),Math.abs(z)))==4)
            atom(receptor,6,x+offset,y,z);
    receptor.ensureHelperArrays(Molecule.cHelperCIP);
    return new NegativeReceptorImage(ligand,receptor).calculate();
  }

  @Test
  void carbonCageVersusRemoteCage() {
    var cage = image(0);
    assertTrue(cage.getPPGaussians().isEmpty());
    var sites = cage.getAtomicGaussians();
    assertFalse(sites.isEmpty());
    for (var a : sites) {
      assertTrue(a.getCenter().getLength() < 4);
      for (var b : sites)
        if (a != b) assertTrue(a.getCenter().distance(b.getCenter()) >= 1.3);
    }
    assertEquals(cage.encode(), image(0).encode());
    assertTrue(image(30).getAtomicGaussians().isEmpty());
  }

  @Test
  void fixedConformationRejectsPlanarInput() {
    var handler = new DescriptorHandlerShape(true);
    assertEquals(0.5, handler.getPpWeight());
    assertFalse(handler.isFlexible());
    var failed = handler.createDescriptor(Runner.parse("CCO"));
    assertSame(DescriptorHandlerShape.FAILED_OBJECT, failed);
    assertTrue(handler.calculationFailed(failed));
    assertTrue(handler.calculationFailed(handler.decode(handler.encode(failed))));
  }
}
