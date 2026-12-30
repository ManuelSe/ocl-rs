import static org.junit.jupiter.api.Assertions.*;
import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class SmallRingLimitTest {
  static StereoMolecule graph(int count) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < count + 5; i++) m.addAtom(i < count ? 5 : 6);
    for (int i = 0; i < count; i++)
      for (int j = 0; j < i; j++) m.addBond(j, i, Molecule.cBondTypeSingle);
    for (int[] edge : new int[][] {{0,1},{0,2},{0,3},{1,3},{2,3},{0,4},{1,4},{2,4}})
      m.addBond(count + edge[0], count + edge[1], Molecule.cBondTypeSingle);
    return m;
  }

  @Test void limit() {
    for (int level : new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRingsSimple,
                                Molecule.cHelperRings, Molecule.cHelperCIP}) {
      StereoMolecule m = graph(7);
      if (level != 0) m.ensureHelperArrays(level);
      m.ensureHelperArrays(Molecule.cHelperRings);
      int bond = m.getBond(7, 9);
      assertTrue(m.getRingSet().getSize() >= RingCollection.MAX_SMALL_RING_COUNT);
      assertTrue(m.isRingBond(bond));
      assertEquals(3, m.getBondRingSize(bond));
      assertFalse(m.isSmallRingBond(bond));
    }
  }

  @Test void controls() {
    StereoMolecule m = graph(0);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertTrue(m.isSmallRingBond(m.getBond(0, 2)));
    m = graph(7);
    for (int i = 0; i < 9; i++) m.addAtom(6);
    for (int i = 12; i < 20; i++) m.addBond(i, i == 19 ? 12 : i + 1, Molecule.cBondTypeSingle);
    int tail = m.addBond(19, 20, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertFalse(m.isRingBond(tail));
    assertFalse(m.isSmallRingBond(tail));
    assertEquals(8, m.getBondRingSize(m.getBond(12, 13)));
    assertFalse(m.isSmallRingBond(m.getBond(12, 13)));
    assertFalse(m.isSmallRingAtom(12));
  }
}
