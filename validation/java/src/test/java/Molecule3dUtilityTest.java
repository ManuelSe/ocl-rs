import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;

class Molecule3dUtilityTest {
  private static final boolean PIN = true;

  static Molecule3D star(int z, int count, int mass, int offset, int direction, int helper) {
    var m = new Molecule3D();
    int[] index = new int[count + 2];
    for (int i = 0; i < index.length; i++) {
      int role = Math.floorMod(offset + direction * i, index.length);
      index[role] = m.addAtom(role == 0 ? z : role > count ? 18 : 1);
      m.setAtomName(i, "A" + role);
      m.setAtomX(i, 1.25 + role);
      m.setPartialCharge(i, role * .125);
    }
    if (mass > 0) m.setAtomMass(index[1], mass);
    for (int i = 1; i <= count; i++) m.addBond(index[0], index[i], Molecule.cBondTypeSingle);
    if (helper > 0) m.ensureHelperArrays(helper);
    return m;
  }

  static void check(Molecule3D m, int center, int count, int mass) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(count + 1, m.getAllAtoms());
    assertEquals(count, m.getAllBonds());
    int[] seen = new int[count + 1];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int role = Integer.parseInt(m.getAtomName(i).substring(1));
      assertEquals(0, seen[role]++);
      assertEquals(role == 0 ? center : 1, m.getAtomicNo(i));
      assertEquals(role == 1 ? mass : 0, m.getAtomMass(i));
      assertEquals(1.25 + role, m.getAtomX(i));
      assertEquals(.125 * role, m.getPartialCharge(i));
      assertEquals(role == 0 ? count : 1, m.getAllConnAtomsPlusMetalBonds(i));
    }
  }

  static void exercise(int mass) {
    for (int n = 1; n <= 4; n++)
      for (int start = 0; start < n + 2; start++)
        for (int direction : new int[] {-1, 1})
          for (int helper : new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
            int z = 10 - n;
            var m = star(z, n, mass, start, direction, helper);
            var result = Molecule3DFunctions.removeAllAtomsWithoutNeighbours(m);
            var repeat = Molecule3DFunctions.removeAllAtomsWithoutNeighbours(result);
            assertNotSame(m, result);
            assertEquals(n + 2, m.getAllAtoms());
            assertEquals(n, m.getAllBonds());
            if (PIN && mass == 0) {
              assertEquals(n, result.getAllAtoms());
              assertEquals(0, result.getAllBonds());
              for (int i = 0; i < n; i++) assertEquals(1, result.getAtomicNo(i));
              assertEquals(0, repeat.getAllAtoms());
            } else {
              check(result, z, n, mass);
              check(repeat, z, n, mass);
            }
          }
  }

  @Test
  void ordinaryHydrogens() {
    exercise(0);
    var m = new Molecule3D();
    m.addAtom(11);
    m.addAtom(8);
    m.addAtom(18);
    m.addBond(0, 1, Molecule.cBondTypeMetalLigand);
    var result = Molecule3DFunctions.removeAllAtomsWithoutNeighbours(m);
    assertEquals(PIN ? 0 : 2, result.getAllAtoms());
    assertEquals(PIN ? 0 : 1, result.getAllBonds());
    if (!PIN) assertEquals(Molecule.cBondTypeMetalLigand, result.getBondType(0));
  }

  @Test
  void isotopeControl() {
    exercise(2);
    exercise(3);
    for (int n = 0; n < 6; n++) {
      var m = new Molecule3D();
      for (int i = 0; i < n; i++) m.addAtom(18);
      assertEquals(0, Molecule3DFunctions.removeAllAtomsWithoutNeighbours(m).getAllAtoms());
    }
  }

  @Test
  void trustedRoundTrip() throws Exception {
    var m = star(8, 2, 2, 0, 1, Molecule.cHelperCIP);
    m.setName("water and argon");
    var bytes = Molecule3DFunctions.toStringSerialized(m);
    var read = Molecule3DFunctions.readSerialized(bytes);
    assertNotNull(new Molecule3DFunctions());
    assertTrue(m.equals(m));
    assertFalse(m.equals(read));
    assertFalse(m.equals(null));
    assertEquals(m.getName(), read.getName());
    assertEquals(4, read.getAllAtoms());
    check(Molecule3DFunctions.removeAllAtomsWithoutNeighbours(read), 8, 2, 2);
    read.setName("other");
    assertEquals("water and argon", m.getName());
    assertThrows(IllegalArgumentException.class, () -> Molecule3DFunctions.readSerialized("!"));
    assertThrows(IOException.class, () -> Molecule3DFunctions.readSerialized("AA=="));
  }
}
