import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator;
import org.junit.jupiter.api.Test;

class Molecule3dClearTest {
  // molecule3d-001
  private static final boolean PIN = true;

  // Detect re-entry without exhausting the JVM stack in the normal suite.
  private static final class Guarded extends Molecule3D {
    boolean clearing;

    @Override
    public void clear() {
      if (clearing) throw new IllegalStateException("recursive clear");
      clearing = true;
      try {
        super.clear();
      } finally {
        clearing = false;
      }
    }
  }

  @Test
  void clearAndExtract() {
    var dest = new Guarded();
    dest.addBond(dest.addAtom(6), dest.addAtom(7), cBondTypeSingle);
    dest.setAtomFlags(0, LIGAND);
    dest.setCovalentLigand(true);
    dest.setAuxiliaryInfo("id", 42);
    assertEquals(2, dest.getNMovables());
    var src = new Molecule3D();
    src.addBond(src.addAtom(6), src.addAtom(6), cBondTypeSingle);
    src.addBond(1, src.addAtom(8), cBondTypeSingle);
    src.setAtomName(2, "O");
    src.ensureHelperArrays(cHelperNeighbours);
    int[] subset = {1, 2};
    if (PIN) {
      assertEquals(
          "recursive clear", assertThrows(IllegalStateException.class, dest::clear).getMessage());
      assertEquals(
          "recursive clear",
          assertThrows(
                  IllegalStateException.class,
                  () -> StructureCalculator.extractFragment(src, dest, subset))
              .getMessage());
    } else {
      dest.clear();
      assertEquals(0, dest.getAllAtoms());
      assertEquals(0, dest.getAllBonds());
      assertEquals(0, dest.getNMovables());
      assertFalse(dest.isCovalentLigand());
      assertTrue(dest.getAuxiliaryInfos().isEmpty());
      assertEquals("", dest.getName());
      assertEquals(0, dest.getAtomFlags(dest.addAtom(6)));
      assertSame(dest, StructureCalculator.extractFragment(src, dest, subset));
      assertEquals(2, dest.getAllAtoms());
      assertEquals(1, dest.getAllBonds());
      assertEquals(6, dest.getAtomicNo(0));
      assertEquals(8, dest.getAtomicNo(1));
      assertEquals("O", dest.getAtomName(1));
    }
    assertEquals(3, src.getAllAtoms());
  }

  @Test
  void parentReset() {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(6), m.addAtom(8), cBondTypeDouble);
    m.clear();
    m.clear();
    assertEquals(0, m.getAllAtoms());
    assertEquals(0, m.getAllBonds());
    assertEquals(0, m.addAtom(7));
  }
}
