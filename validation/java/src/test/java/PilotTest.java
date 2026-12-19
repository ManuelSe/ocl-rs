import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;

class PilotTest {
  @Test
  void origin() throws Exception {
    assertEquals(
        Path.of("../../.cache/source/target/openchemlib-2026.12.1.jar").toRealPath(),
        Path.of(Molecule.class.getProtectionDomain().getCodeSource().getLocation().toURI())
            .toRealPath());
  }

  @Test
  void traversal() {
    assertEquals(Runner.parse("CCO").getIDCode(), Runner.parse("OCC").getIDCode());
  }

  @Test
  void mirror() {
    assertNotEquals(
        Runner.parse("C[C@H](O)F").getIDCode(), Runner.parse("C[C@@H](O)F").getIDCode());
  }

  @Test
  void geometric() {
    assertNotEquals(Runner.parse("F/C=C/F").getIDCode(), Runner.parse("F/C=C\\F").getIDCode());
  }

  @Test
  void ringEdit() {
    var m = Runner.parse("C1CC1");
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertTrue(m.isRingBond(0));
    m.deleteBond(0);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertFalse(m.isRingBond(0));
    assertEquals(Runner.parse("CCC").getIDCode(), m.getIDCode());
  }

  @Test
  void hydrogenPermutation() {
    var m = new StereoMolecule();
    m.addAtom(1);
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    m.addBond(1, 2, Molecule.cBondTypeSingle);
    assertArrayEquals(new int[] {2, 1, 0}, m.getHandleHydrogenMap());
    assertArrayEquals(new int[] {1, 0}, m.getHandleHydrogenBondMap());
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(2, m.getAtoms());
    assertEquals(3, m.getAllAtoms());
    assertArrayEquals(
        new int[] {8, 6, 1}, new int[] {m.getAtomicNo(0), m.getAtomicNo(1), m.getAtomicNo(2)});
    assertEquals(1, m.getBond(2, 1));
    assertEquals(0, m.getBond(1, 0));
  }

  @Test
  void customLabel() {
    var m = Runner.parse("CO");
    m.setAtomCustomLabel(0, "site-A");
    var code = new Canonizer(m, Canonizer.ENCODE_ATOM_CUSTOM_LABELS).getIDCode();
    var copy = new IDCodeParser().getCompactMolecule(code);
    int c = copy.getAtomicNo(0) == 6 ? 0 : 1;
    assertEquals("site-A", copy.getAtomCustomLabel(c));
  }

  @Test
  void failure() {
    assertNull(Runner.parse("C1CC"));
    assertNotNull(Runner.parse("C"));
  }
}
