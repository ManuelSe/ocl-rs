import static com.actelion.research.chem.ScaffoldHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ScaffoldSelectionTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String s) {
    var m=new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule(s);
    assertNotNull(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void same(String expected,StereoMolecule actual) {
    assertNotNull(actual);
    var reference=molecule(expected);
    reference.setFragment(actual.isFragment());
    assertEquals(reference.getIDCode(),actual.getIDCode());
  }

  @Test void acyclic() {
    for (String s:List.of("CC","CC=O","C=C=C","CCC.CC")) {
      var a=molecule(s);
      assertNull(findMurckoScaffold(a));
      assertNull(findMostCentralRingSystem(a));
      assertNull(getMurckoScaffold(a,false));
      assertNull(getMostCentralRingSystem(a));
      var b=new StereoMolecule(a);
      createMurckoScaffold(a,false);
      createMostCentralRingSystem(b);
      assertEquals(0,a.getAllAtoms());
      assertEquals(0,b.getAllAtoms());
    }
  }

  @Test void largeRings() {
    for (int n=8;n<=24;n++) {
      String ring="C1"+"C".repeat(n-1)+"1";
      var a=molecule("N"+ring);
      assertEquals(0,a.getRingSet().getSize());
      assertEquals(n,a.getAtomRingSize(1));
      boolean[] members=new boolean[n+1];
      Arrays.fill(members,1,members.length,true);
      assertArrayEquals(PIN ? null : members,findMurckoScaffold(a));
      assertArrayEquals(PIN ? null : members,findMostCentralRingSystem(a));
      var b=new StereoMolecule(a);
      if (PIN) {
        assertNull(getMurckoScaffold(a,false));
        assertNull(getMostCentralRingSystem(a));
      } else {
        same(ring,getMurckoScaffold(a,false));
        same(ring,getMostCentralRingSystem(a));
      }
      same("N"+ring,a);
      createMurckoScaffold(a,false);
      createMostCentralRingSystem(b);
      assertEquals(PIN ? 0 : n,a.getAllAtoms());
      assertEquals(PIN ? 0 : n,b.getAllAtoms());
    }
  }

  @Test void mixedSizes() {
    var a=molecule("C1CC1.C1CCCCCCC1");
    assertEquals(1,a.getRingSet().getSize());
    boolean[] all=new boolean[11];
    Arrays.fill(all,true);
    assertArrayEquals(all,findMurckoScaffold(a));
    same("C1CC1.C1CCCCCCC1",getMurckoScaffold(a,false));
    same("C1CC1",getMostCentralRingSystem(a));
  }

  @Test void ordinaryHydrogen() {
    for (String s:List.of("[H]C1CC1","[H]CC1CC1","[H]C([H])C1CC1")) {
      var a=molecule(s);
      assertTrue(a.getAllBonds()>a.getBonds());
      var b=new StereoMolecule(a);
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class,()->findMostCentralRingSystem(a));
        assertThrows(ArrayIndexOutOfBoundsException.class,()->getMostCentralRingSystem(a));
        assertThrows(ArrayIndexOutOfBoundsException.class,()->createMostCentralRingSystem(b));
      } else {
        same("C1CC1",getMostCentralRingSystem(a));
        createMostCentralRingSystem(b);
        same("C1CC1",b);
        assertEquals(3,b.getAllAtoms());
      }
      same("C1CC1",getMurckoScaffold(a,true));
      int extra=a.getAllAtoms()-a.getAtoms();
      createMurckoScaffold(a,true);
      assertEquals(PIN ? 3+extra : 3,a.getAllAtoms());
      if (!PIN) same("C1CC1",a);
    }
  }

  @Test void hydrogenControl() {
    for (String s:List.of("C1CC1","CC1CC1","[2H]C1CC1")) {
      var a=molecule(s);
      same("C1CC1",getMostCentralRingSystem(a));
      same("C1CC1",getMurckoScaffold(a,false));
      createMostCentralRingSystem(a);
      same("C1CC1",a);
    }
  }

  @Test void ringAndCarbonyl() {
    var a=molecule("CC1CC(=O)N1");
    String id=a.getIDCode();
    assertTrue(getMurckoScaffold(a,false).isFragment());
    assertTrue(getMostCentralRingSystem(a).isFragment());
    assertFalse(a.isFragment());
    assertArrayEquals(new boolean[]{false,true,true,true,true,true},findMurckoScaffold(a));
    assertArrayEquals(new boolean[]{false,true,true,true,false,true},findMostCentralRingSystem(a));
    same("O=C1CCN1",getMurckoScaffold(a,false));
    same("C1CCN1",getMostCentralRingSystem(a));
    same("CC1CCC1",getMurckoScaffold(a,true));
    assertEquals(id,a.getIDCode());
    createMurckoScaffold(a,false);
    same("O=C1CCN1",a);
    makeSkeleton(a);
    same("CC1CCC1",a);
  }

  @Test void polycycles() {
    for (String ring:List.of("C1CCC2CCCCC2C1","C1CC2(C1)CCC2","C1CC2CCC1C2","c1ccccc1")) {
      var m=molecule("CC"+ring);
      same(ring,getMurckoScaffold(m,false));
      same(ring,getMostCentralRingSystem(m));
      createMostCentralRingSystem(m);
      same(ring,m);
    }
  }

  @Test void linkedRings() {
    // Three equal triangles in a path. The middle one minimizes the
    // summed distance to all atoms, irrespective of traversal.
    for (int gap=0;gap<=5;gap++) {
      String linker="C".repeat(gap);
      String rings="C1CC1"+linker+"C1NC1"+linker+"C1CC1";
      var m=molecule("F"+rings+"F");
      same(rings,getMurckoScaffold(m,false));
      same("C1NC1",getMostCentralRingSystem(m));
      assertEquals(11+2*gap,m.getAllAtoms());
    }
  }
}
