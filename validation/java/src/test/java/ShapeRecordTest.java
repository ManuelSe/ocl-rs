import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.DonorPoint;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ShapeRecordTest {
  private static final boolean PIN = true;
  private static final double EPS = .003; // 13-bit volume coordinates, small molecules only

  private static StereoMolecule formyl(int isotope,boolean canonical) {
    var m = new StereoMolecule();
    int c=canonical ? 1 : 0, o=1-c;
    m.addAtom(canonical ? 8 : 6);
    m.addAtom(canonical ? 6 : 8);
    m.addAtom(1);
    m.addAtom(1);
    m.setAtomMass(2,isotope);
    m.addBond(c,o,2);
    m.addBond(c,2,1);
    m.addBond(c,3,1);
    m.getAtomCoordinates(o).set(1.2,0,0);
    m.getAtomCoordinates(2).set(-.6,.9,0);
    m.getAtomCoordinates(3).set(-.6,-.9,0);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static PheSAMolecule pair(DescriptorHandlerShape h,StereoMolecule m) {
    var poses = new ConformerSet();
    var first = new Conformer(m);
    poses.add(first);
    var second = new Conformer(m);
    second.getCoordinates(2).y=1.0;
    second.getCoordinates(3).y=-.8;
    poses.add(second);
    var shape = h.createDescriptor(poses);
    assertEquals(2,shape.getVolumes().size());
    assertEquals(2,h.getPreProcessTransformations().size());
    String before = shape.getVolumes().getFirst().encodeFull();
    String wire = h.encode(shape);
    assertEquals(before,shape.getVolumes().getFirst().encodeFull());
    assertEquals(wire,h.encode(shape));
    var restored = h.decode(wire.getBytes(StandardCharsets.UTF_8));
    assertEquals(2,restored.getVolumes().size());
    return restored;
  }

  private static int mismatches(PheSAMolecule shape) {
    int n=0;
    for (var v : shape.getVolumes())
      for (var g : v.getAtomicGaussians())
        if (g.getAtomicNo()!=shape.getMolecule().getAtomicNo(g.getAtomId())) n++;
    return n;
  }

  private static void distances(PheSAMolecule shape,int isotope) {
    assertEquals(0,mismatches(shape));
    for (int i=0;i<2;i++) {
      var v = shape.getVolumes().get(i);
      var m = shape.getConformer(v);
      assertEquals(4,m.getAllAtoms());
      int c=-1,o=-1;
      for (int k=0;k<4;k++) {
        if (m.getAtomicNo(k)==6) c=k;
        if (m.getAtomicNo(k)==8) o=k;
      }
      var carbon = m.getAtomCoordinates(c);
      assertEquals(1.2,carbon.distance(m.getAtomCoordinates(o)),EPS);
      int found=0;
      for (int k=0;k<4;k++) {
        if (m.getAtomicNo(k)!=1) continue;
        assertEquals(c,m.getConnAtom(k,0));
        if (m.getAtomMass(k)==isotope) found++;
        double dy = i==0 ? .9 : m.getAtomMass(k)>0 ? 1 : .8;
        if (isotope>0 || i==0)
          assertEquals(Math.hypot(.6,dy),carbon.distance(m.getAtomCoordinates(k)),EPS);
      }
      assertEquals(isotope==0 ? 2 : 1,found);
    }
  }

  @Test
  void canonicalInput() {
    var h = new DescriptorHandlerShape(true);
    distances(pair(h,formyl(0,true)),0);
    var m = formyl(0,false);
    var v = new MolecularVolume(m);
    v.calcCOM();
    var center = new Coordinates(v.getCOM());
    assertTrue(center.x>0 && center.x<.6);
    v.translateToCOM(center);
    assertEquals(0,v.getCOM().getLength(),1e-12);
    assertEquals(-.6-center.x,v.getHydrogens().get(0).x,1e-12);
    var shape = new PheSAMolecule(m,v);
    assertEquals(0,shape.getConformer(v).getAtomCoordinates(3).distance(v.getHydrogens().get(1)));
  }

  private static void isotopeRefresh(int mass) {
    var m = formyl(mass,false);
    var v = new MolecularVolume(m);
    var pose = new Conformer(m);
    pose.getCoordinates(2).z=2;
    pose.getCoordinates(3).z=3;
    v.update(pose);
    assertEquals(PIN ? 3 : 2,v.getHydrogens().get(0).z);
    assertEquals(PIN ? 0 : 3,v.getHydrogens().get(1).z);
    m.getAtomCoordinates(2).z=4;
    m.getAtomCoordinates(3).z=5;
    v.update(m);
    assertEquals(PIN ? 5 : 4,v.getHydrogens().get(0).z);
    assertEquals(PIN ? 0 : 5,v.getHydrogens().get(1).z);
    v.createCanonicalOrientation(new Conformer(m));
    assertEquals(2,v.getHydrogens().size());
  }

  private static void ligand(DescriptorHandlerShape h,String smiles) {
    var input = new SmilesParser().parseMolecule(smiles);
    var conformer = new ConformerGenerator(12345L,null,false).getOneConformer(input);
    assertNotNull(conformer);
    var poses = new ConformerSet();
    poses.add(conformer);
    var shape = h.createDescriptor(poses);
    var original = shape.getConformer(0);
    var copy = h.decode(h.encode(shape));
    var restored = copy.getConformer(0);
    assertEquals(original.getAllAtoms(),restored.getAllAtoms());
    if (PIN) {
      assertTrue(mismatches(copy)>0 || maxBond(restored)>2);
      return;
    }
    assertEquals(0,mismatches(copy));
    assertEquals(new SmilesParser().parseMolecule(smiles).getIDCode(),original.getIDCode(),smiles);
    assertEquals(original.getIDCode(),restored.getIDCode(),smiles);
    assertArrayEquals(bonds(original),bonds(restored),EPS,smiles);
    assertEquals(maxBond(original),maxBond(restored),EPS);
    for (var g : copy.getVolumes().getFirst().getPPGaussians())
      if (g.getPharmacophorePoint() instanceof DonorPoint p) {
        int[] indices = p.getAtomIndices();
        assertEquals(1,restored.getAtomicNo(indices[1]));
        assertEquals(indices[0],restored.getConnAtom(indices[1],0));
      }
  }

  private static double[] bonds(StereoMolecule m) {
    double[] lengths = new double[m.getAllBonds()];
    for (int b=0;b<lengths.length;b++) {
      int a=m.getBondAtom(0,b), c=m.getBondAtom(1,b);
      int x=m.getAtomicNo(a), y=m.getAtomicNo(c);
      lengths[b] = 1000*Math.min(x,y)+10*Math.max(x,y)
          + m.getAtomCoordinates(a).distance(m.getAtomCoordinates(c));
    }
    Arrays.sort(lengths);
    return lengths;
  }

  private static double maxBond(StereoMolecule m) {
    double max=0;
    for (int b=0;b<m.getAllBonds();b++) {
      var x = m.getAtomCoordinates(m.getBondAtom(0,b));
      max = Math.max(max,x.distance(m.getAtomCoordinates(m.getBondAtom(1,b))));
    }
    return max;
  }

  @Test
  void orderAndIsotopes() {
    var h = new DescriptorHandlerShape(true);
    for (int mass : new int[]{2,3}) isotopeRefresh(mass);
    for (int mass : new int[]{0,2,3}) {
      var d = pair(h,formyl(mass,false));
      if (PIN) assertTrue(mismatches(d)>0);
      else distances(d,mass);
    }
    for (String text : List.of("CO","CCO","CNC","CCOCCN","CCCCCC","C[C@H](O)F","C[C@@H](O)F"))
      ligand(h,text);
  }
}
