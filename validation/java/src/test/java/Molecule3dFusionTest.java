import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dFusionTest {
  // molecule3d-004
  private static final boolean PIN = true;

  private static Molecule3D pair(int type) {
    var m = new Molecule3D();
    m.addBond(m.addAtom(6), m.addAtom(7), type);
    m.setAtomName(1, "N");
    return m;
  }

  @Test
  void typeAndOffset() {
    for (int type :
        new int[] {
          cBondTypeSingle,
          cBondTypeDouble,
          cBondTypeTriple,
          cBondTypeDelocalized,
          cBondTypeUp,
          cBondTypeDown,
          cBondTypeCross,
          cBondTypeMetalLigand
        }) {
      var src = pair(type);
      var dest = pair(cBondTypeSingle);
      int initialOrder = src.getBondOrder(0);
      assertEquals(type, src.getBondType(0));
      assertEquals(2, dest.fusion(src));
      assertEquals(4, dest.getAllAtoms());
      assertEquals(2, dest.getAllBonds());
      assertEquals(cBondTypeSingle, dest.getBondType(0));
      assertEquals(2, dest.getBondAtom(0, 1));
      assertEquals(3, dest.getBondAtom(1, 1));
      assertEquals("N", dest.getAtomName(3));
      assertEquals(PIN ? initialOrder : type, dest.getBondType(1));
      if (type == cBondTypeTriple) assertEquals(PIN ? 0 : 3, dest.getBondOrder(1));
      assertEquals(type, src.getBondType(0));
      assertEquals(2, src.getAllAtoms());
    }
  }

  @Test
  void ordinaryFragments() {
    var m = pair(cBondTypeSingle);
    assertEquals(2, m.fusion(new Molecule3D()));
    assertThrows(IllegalArgumentException.class, () -> m.fusion(m));
    assertEquals(2, m.fusion(pair(cBondTypeDouble)));
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(-1, m.getBond(1, 2));
    assertEquals(1, m.getBond(3, 2));
    var fragments = m.getFragments();
    assertEquals(2, fragments.length);
    assertEquals(1, fragments[0].getBondOrder(0));
    assertEquals(2, fragments[1].getBondOrder(0));
  }
}
