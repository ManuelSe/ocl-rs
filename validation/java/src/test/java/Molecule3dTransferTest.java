import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class Molecule3dTransferTest {
  // molecule3d-003
  private static final boolean PIN = true;

  private static Molecule3D source() {
    var m = new Molecule3D();
    m.addAtom(7);
    m.setAtomCharge(0, 1);
    m.setAtomMass(0, 15);
    m.setAtomMapNo(0, 11, false);
    m.setAtomCustomLabel(0, "ammonium");
    m.setCoordinates(0, new Coordinates(4.5, -3, 2));
    m.setPartialCharge(0, 0.125);
    m.setAtomFlags(0, LIGAND | IMPORTANT);
    m.setAtomDescription(0, "site");
    return m;
  }

  private static void verifyAtom(Molecule m, int a) {
    assertEquals(7, m.getAtomicNo(a));
    assertEquals(1, m.getAtomCharge(a));
    assertEquals(15, m.getAtomMass(a));
    assertEquals(11, m.getAtomMapNo(a));
    assertEquals("ammonium", m.getAtomCustomLabel(a));
    assertEquals(4.5, m.getAtomX(a));
    assertEquals(-3, m.getAtomY(a));
    assertEquals(2, m.getAtomZ(a));
  }

  @Test
  void appendAndCompress() {
    var src = source();
    src.setPPP(0, new int[] {3, 5});
    var m = new Molecule3D(1, 1);
    m.setAtomX(m.addAtom(6), 12);
    int a = m.addAtom(src, 0);
    assertEquals(1, a);
    assertEquals(12, m.getAtomX(0));
    assertEquals(7, m.getAtomicNo(a));
    assertEquals(0.125, m.getPartialCharge(a));
    assertEquals(LIGAND | IMPORTANT, m.getAtomFlags(a));
    assertEquals("site", m.getAtomDescription(a));
    assertArrayEquals(new int[] {3, 5}, m.getPPP(a));
    if (PIN) {
      assertEquals(0, m.getAtomCharge(a));
      assertEquals(0, m.getAtomMass(a));
      assertEquals(0, m.getAtomMapNo(a));
      assertNull(m.getAtomCustomLabel(a));
      assertEquals(0, m.getAtomX(a));
      assertSame(src.getPPP(0), m.getPPP(a));
    } else {
      verifyAtom(m, a);
      m.getPPP(a)[0] = 9;
      assertEquals(3, src.getPPP(0)[0]);
    }
    // The pin logs an array identity when the PPP value is dropped.
    var output = System.out;
    try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
      System.setOut(quiet);
      var copy = new Molecule3D();
      src.copyAtom(copy, 0, 0, 0);
      m.deleteAtom(0);
      if (PIN) {
        assertNull(copy.getPPP(0));
        assertNull(m.getPPP(0));
      } else {
        assertArrayEquals(new int[] {3, 5}, copy.getPPP(0));
        assertNotSame(src.getPPP(0), copy.getPPP(0));
        assertArrayEquals(new int[] {9, 5}, m.getPPP(0));
        verifyAtom(m, 0);
      }
    } finally {
      System.setOut(output);
    }
    verifyAtom(src, 0);
    var tiny = new Molecule3D(1, 1);
    src.addAtom(6);
    src.setAtomZ(src.addAtom(8), -2);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> tiny.addAtom(src, 2));
    else {
      assertEquals(0, tiny.addAtom(src, 2));
      assertEquals(-2, tiny.getAtomZ(0));
    }
  }

  @Test
  void ordinaryCopy() {
    var src = source();
    for (Molecule dest : new Molecule[] {new StereoMolecule(), new Molecule3D()}) {
      int a = src.copyAtom(dest, 0, 0, 0);
      verifyAtom(dest, a);
      dest.setAtomX(a, 99);
      verifyAtom(src, 0);
    }
  }
}
