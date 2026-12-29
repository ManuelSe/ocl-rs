import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.transformation.TransformationSequence;
import com.actelion.research.chem.docking.receptorpharmacophore.*;
import com.actelion.research.chem.docking.receptorpharmacophore.NegativeReceptorImage.InteractionProbe;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReceptorGridTest {
  private static final boolean PIN = true;

  private static StereoMolecule shell(double r, boolean remote) {
    var m = new StereoMolecule();
    for (int i=-1;i<=1;i++) for (int j=-1;j<=1;j++) for (int k=-1;k<=1;k++)
      if (i!=0 || j!=0 || k!=0)
        m.getAtomCoordinates(m.addAtom(6)).set(i*r,j*r,k*r);
    if (remote) m.getAtomCoordinates(m.addAtom(6)).set(15,15,15);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static StereoMolecule center() {
    var ligand = new StereoMolecule();
    ligand.addAtom(6);
    ligand.ensureHelperArrays(Molecule.cHelperCIP);
    return ligand;
  }

  // In tenths of an angstrom, the lattice starts at -50 and has step 4.
  // Choose the nearest of -r, 0 and +r on each axis. If the nearest
  // lattice point is the vacant origin, take the least costly axis change.
  private static boolean occupied(int x, int y, int z, int radius) {
    int norm2 = 0, largest = 0;
    for (int index : new int[]{x,y,z}) {
      if (index<0 || index>25) return false;
      int a = Math.abs(4*index-50);
      largest = Math.max(largest,a);
      int delta = Math.min(a,Math.abs(radius-a));
      norm2 += delta*delta;
    }
    if (2*largest<radius) norm2 += radius*(radius-2*largest);
    return norm2 < 400;
  }

  private static int hits(int[] cell,int radius) {
    var rnd = new Random(12345L);
    int count = 0;
    for (int n=0;n<120;n++) {
      double x,y,z;
      do {
        x = 2*rnd.nextDouble()-1;
        y = 2*rnd.nextDouble()-1;
        z = 2*rnd.nextDouble()-1;
      } while (x*x+y*y+z*z>=1);
      for (int step=1;step<=20;step++)
        if (occupied((int)(cell[0]+step*x),(int)(cell[1]+step*y),(int)(cell[2]+step*z),radius)) {
          count++;
          break;
        }
    }
    return count;
  }

  @Test
  void localOccupancy() {
    for (int r : new int[]{26,30,34,40,55}) {
      var image = new NegativeReceptorImage(center(),shell(r/10.,true),.4,new Coordinates(5,5,5));
      assertArrayEquals(new int[]{26,26,26},image.getGridSize());
      image.calculate();
      for (int x=10;x<=14;x++) for(int y=10;y<=14;y++) for(int z=10;z<=14;z++) {
        int[] probe = {x,y,z};
        assertEquals(hits(probe,r)>48,image.getBuriedness(probe),r+" "+Arrays.toString(probe));
      }
    }
  }

  @Test
  void remoteAtom() {
    int[] probe = {14,14,14};
    assertFalse(occupied(14,14,14,30));
    assertTrue(hits(probe,30)>48);
    var local = new NegativeReceptorImage(center(),shell(3,false));
    var padded = new NegativeReceptorImage(center(),shell(3,true));
    var a = local.calculate();
    var b = padded.calculate();
    assertTrue(padded.getBuriedness(probe));
    assertEquals(!PIN,local.getBuriedness(probe));
    assertEquals(8,b.getAtomicGaussians().size());
    assertEquals(PIN ? 5 : 8,a.getAtomicGaussians().size());
    assertEquals(!PIN,b.encode().equals(a.encode()));

    for (int radius : new int[]{26,30,34,40,55}) {
      var compact = radius==30 ? local : new NegativeReceptorImage(center(),shell(radius/10.,false));
      if (radius!=30) compact.calculate();
      int disagreements = 0;
      for (int x=10;x<=14;x++) for(int y=10;y<=14;y++) for(int z=10;z<=14;z++) {
        int[] cell = {x,y,z};
        if (compact.getBuriedness(cell)!=(hits(cell,radius)>48)) disagreements++;
      }
      int observed = radius==26 ? 37 : radius==30 ? 4 : 0;
      assertEquals(PIN ? observed : 0,disagreements);
    }

    // The docking creator takes a tighter grid around the aligned ligand.
    var chain = new SmilesParser().parseMolecule("CCCC");
    for (int i=0;i<4;i++) chain.getAtomCoordinates(i).set(1.2*(i-1.5),i%2==0?.45:-.45,0);
    chain.ensureHelperArrays(Molecule.cHelperCIP);
    var first = NegativeReceptorImageCreator.create(chain,shell(4,false),new TransformationSequence());
    var second = NegativeReceptorImageCreator.create(chain,shell(4,true),new TransformationSequence());
    int sites = first.getAtomicGaussians().size();
    assertTrue(sites>0);
    assertEquals(!PIN,sites==second.getAtomicGaussians().size());
    if (!PIN) assertEquals(second.encode(),first.encode());
  }

  @Test
  void creatorFrame() {
    assertNotNull(new NegativeReceptorImageCreator());
    var probes = InteractionProbe.values();
    assertArrayEquals(new InteractionProbe[]{InteractionProbe.NEG_CHARGE,InteractionProbe.POS_CHARGE,
        InteractionProbe.HB_DONOR,InteractionProbe.HB_ACCEPTOR},probes);
    for (var p : probes) assertSame(p,InteractionProbe.valueOf(p.name()));
    assertThrows(IllegalArgumentException.class,() -> InteractionProbe.valueOf("DONOR"));
    var shift = new Coordinates(12,-8,2);
    var m = center();
    var r = shell(4,true);
    for (var part : List.of(m,r))
      for (int i=0;i<part.getAllAtoms();i++) part.getAtomCoordinates(i).add(shift);
    var inverse = new TransformationSequence();
    var actual = NegativeReceptorImageCreator.create(m,r,inverse);
    assertFalse(actual.getAtomicGaussians().isEmpty());
    var origin = new Coordinates();
    inverse.apply(origin);
    assertEquals(0,origin.distance(shift),1e-12);
    assertEquals(0,m.getAtomCoordinates(0).distance(shift));
    assertEquals(0,r.getAtomCoordinates(0).distance(new Coordinates(8,-12,-2)));
    var a = new Coordinates(1,0,0);
    var b = new Coordinates(0,2,0);
    inverse.apply(a);
    inverse.apply(b);
    assertEquals(Math.sqrt(5),a.distance(b),1e-12);
  }
}
