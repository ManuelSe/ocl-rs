import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.editor.GenericEditorArea;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.util.*;
import org.junit.jupiter.api.Test;

class EditorStereoTest {
  private static final boolean PIN = true;

  static class Canvas implements GenericCanvas, AutoCloseable {
    Graphics2D graphics = new BufferedImage(640, 360, BufferedImage.TYPE_INT_ARGB).createGraphics();
    GenericDrawContext context = new SwingDrawContext(graphics);
    GenericEditorArea area =
        new GenericEditorArea(
            new StereoMolecule(),
            0,
            new SwingUIHelper(null) {
              @Override
              public void runLater(Runnable task) {}
            },
            this);

    public double getCanvasWidth() {
      return 640;
    }

    public double getCanvasHeight() {
      return 360;
    }

    public void repaint() {}

    public int getBackgroundRGB() {
      return 0xffffffff;
    }

    public GenericDrawContext getDrawContext() {
      return context;
    }

    public void close() {
      graphics.dispose();
    }

    boolean layout() {
      if (PIN && ExtendedMolecule.class.desiredAssertionStatus()) {
        AssertionError failure =
            assertThrows(AssertionError.class, () -> area.paintContent(context));
        assertEquals("setStereoBondsFromParity", failure.getStackTrace()[0].getMethodName());
        return false;
      }
      area.paintContent(context);
      return true;
    }
  }

  static StereoMolecule center(int bond) {
    StereoMolecule m = new StereoMolecule();
    int[] elements = {6, 9, 17, 35};
    double[] x = {0, 1, -0.5, -0.5}, y = {0, 0, -0.866, 0.866};
    for (int i = 0; i < 4; i++) {
      m.addAtom(elements[i]);
      m.setAtomX(i, x[i]);
      m.setAtomY(i, y[i]);
      if (i > 0) m.addBond(0, i, i == 1 ? bond : Molecule.cBondTypeSingle);
    }
    return m;
  }

  static String identity(StereoMolecule mol) {
    return new StereoMolecule(mol).getIDCode();
  }

  @Test
  void enantiomers() {
    String plain = identity(center(Molecule.cBondTypeSingle));
    Set<String> ids = new HashSet<>();
    for (int level :
        new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
      for (int bond : new int[] {Molecule.cBondTypeUp, Molecule.cBondTypeDown}) {
        StereoMolecule m = center(bond);
        if (level != 0) m.ensureHelperArrays(level);
        String id = identity(m);
        assertNotEquals(plain, id);
        ids.add(id);
        try (Canvas c = new Canvas()) {
          c.area.setFragments(new StereoMolecule[] {m});
          assertEquals(id, identity(c.area.getMolecule()));
          if (c.layout()) {
            assertEquals(
                PIN && level != Molecule.cHelperCIP ? plain : id, identity(c.area.getMolecule()));
            assertEquals(id, identity(c.area.getFragments()[0]));
          }
        }
      }
    }
    assertEquals(2, ids.size());
  }

  @Test
  void reaction() {
    Reaction r = new Reaction();
    r.addReactant(center(Molecule.cBondTypeUp));
    r.addProduct(center(Molecule.cBondTypeDown));
    try (Canvas c = new Canvas()) {
      c.area.setReaction(r);
      String before = identity(c.area.getMolecule());
      if (c.layout()) {
        String after = identity(c.area.getMolecule());
        assertEquals(!PIN, before.equals(after));
        assertEquals(1, c.area.getReaction().getReactants());
        assertEquals(1, c.area.getReaction().getProducts());
        assertNotEquals(identity(r.getReactant(0)), identity(r.getProduct(0)));
      }
    }
  }

  @Test
  void explicitHydrogen() {
    StereoMolecule m = center(Molecule.cBondTypeDown);
    m.setAtomMass(0, 13);
    m.addAtom(1);
    m.setAtomX(4, -1);
    m.setAtomY(4, 0);
    m.addBond(0, 4, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    try (Canvas c = new Canvas()) {
      c.area.setFragments(new StereoMolecule[] {m});
      String before = identity(m);
      if (c.layout()) {
        StereoMolecule result = c.area.getMolecule();
        assertEquals(5, result.getAllAtoms());
        assertEquals(13, result.getAtomMass(0));
        assertEquals(1, result.getAtomicNo(4));
        assertEquals(before, identity(result));
      }
    }
  }

  @Test
  void singleMolecule() {
    try (Canvas c = new Canvas()) {
      StereoMolecule m = center(Molecule.cBondTypeUp);
      String id = identity(m);
      c.area.setMolecule(m);
      c.area.paintContent(c.context);
      assertEquals(id, identity(c.area.getMolecule()));
    }
  }
}
