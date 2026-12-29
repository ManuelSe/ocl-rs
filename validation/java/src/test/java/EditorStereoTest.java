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

  // H at local index zero swaps with fluorine on neighbour preparation. In
  // the merged graph, plain H also trades places with atoms of other parts.
  static StereoMolecule mapped(int base, int[] elements, double[] x, double[] y) {
    var m = new StereoMolecule();
    for (int i = 0; i < elements.length; i++) {
      m.addAtom(elements[i]);
      m.setAtomMapNo(i, base + i, false);
      m.setAtomX(i, x[i]);
      m.setAtomY(i, y[i]);
    }
    return m;
  }

  static StereoMolecule hydrogenFirst(int isotope, boolean onHydrogen) {
    var m =
        mapped(
            1,
            new int[] {1, 6, 35, 17, 9},
            new double[] {0, 0, 1, 0, -1},
            new double[] {-1, 0, 0, 1, 0});
    m.setAtomMass(0, isotope);
    m.addBond(1, 0, onHydrogen ? Molecule.cBondTypeDown : Molecule.cBondTypeSingle);
    m.addBond(1, 2, onHydrogen ? Molecule.cBondTypeSingle : Molecule.cBondTypeUp);
    m.addBond(1, 3, Molecule.cBondTypeSingle);
    m.addBond(1, 4, Molecule.cBondTypeSingle);
    return m;
  }

  static StereoMolecule hydroxyl() {
    var m = mapped(10, new int[] {1, 8, 6}, new double[] {0, 1, 1.5}, new double[] {0, 0, 0.866});
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    m.addBond(1, 2, Molecule.cBondTypeSingle);
    return m;
  }

  static int byMap(StereoMolecule m, int map) {
    for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomMapNo(i) == map) return i;
    throw new AssertionError("missing atom " + map);
  }

  static void mappedLayout(
      int isotope, boolean onHydrogen, int mode, boolean reverse, boolean prepareMerged) {
    var chiral = hydrogenFirst(isotope, onHydrogen);
    var alcohol = hydroxyl();
    var mixture =
        reverse ? new StereoMolecule[] {alcohol, chiral} : new StereoMolecule[] {chiral, alcohol};
    var original = identity(chiral);
    var ref = new StereoMolecule(chiral);
    ref.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(Molecule.cAtomCIPParityRorM, ref.getAtomCIPParity(byMap(ref, 2)));
    try (Canvas c = new Canvas()) {
      if (mode == 0) c.area.setFragments(mixture);
      else if (mode == 1) c.area.setReaction(new Reaction(mixture, 1));
      else {
        var markush = new MarkushStructure();
        for (var m : mixture) markush.addCore(m);
        c.area.setMarkushStructure(markush);
      }
      if (prepareMerged) c.area.getMolecule().ensureHelperArrays(Molecule.cHelperCIP);
      if (!c.layout()) return;
      var merged = new StereoMolecule(c.area.getMolecule());
      merged.invalidateHelperArrays(Molecule.cHelperAll);
      merged.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(original, identity(chiral));
      assertEquals(8, merged.getAllAtoms());
      assertEquals(6, merged.getAllBonds());
      assertEquals(isotope, merged.getAtomMass(byMap(merged, 1)));
      assertEquals(Molecule.cAtomCIPParityRorM, merged.getAtomCIPParity(byMap(merged, 2)));
      for (var piece : mixture) {
        for (int i = 0; i < piece.getAllAtoms(); i++) {
          int j = byMap(merged, piece.getAtomMapNo(i));
          assertEquals(piece.getAtomicNo(i), merged.getAtomicNo(j));
          assertEquals(piece.getAtomX(i), merged.getAtomX(j), 1e-7);
          assertEquals(piece.getAtomY(i), merged.getAtomY(j), 1e-7);
        }
        for (int b = 0; b < piece.getAllBonds(); b++) {
          int a = byMap(merged, piece.getAtomMapNo(piece.getBondAtom(0, b)));
          int z = byMap(merged, piece.getAtomMapNo(piece.getBondAtom(1, b)));
          assertTrue(merged.getBond(a, z) >= 0);
        }
      }
    }
  }

  @Test
  void hydrogenOrder() {
    // The pin reaches the invalid parity precondition with assertions on.
    // With assertions off, characterize the unprepared H-first witness.
    if (PIN && !ExtendedMolecule.class.desiredAssertionStatus()) {
      try (Canvas c = new Canvas()) {
        var chiral = hydrogenFirst(0, false);
        c.area.setFragments(new StereoMolecule[] {chiral, hydroxyl()});
        c.area.paintContent(c.context);
        var p = new StereoMolecule(c.area.getMolecule());
        p.invalidateHelperArrays(Molecule.cHelperAll);
        p.ensureHelperArrays(Molecule.cHelperCIP);
        assertEquals(0, p.getAtomCIPParity(byMap(p, 2)));
        assertNotEquals(chiral.getAtomX(byMap(chiral, 1)), p.getAtomX(byMap(p, 1)), 1e-7);
      }
      return;
    }
    for (int isotope : new int[] {0, 2, 3})
      for (boolean onHydrogen : new boolean[] {false, true})
        for (int mode = 0; mode < 3; mode++)
          for (boolean reverse : new boolean[] {false, true})
            for (boolean prepareMerged : new boolean[] {false, true})
              mappedLayout(isotope, onHydrogen, mode, reverse, prepareMerged);
  }

  @Test
  void queryHydrogenPolicy() {
    for (boolean protectFragments : new boolean[] {false, true})
      for (boolean protectCombined : new boolean[] {false, true})
        for (boolean wedgeToHydrogen : new boolean[] {false, true})
          for (boolean reverse : new boolean[] {false, true}) {
            var chiral = hydrogenFirst(0, wedgeToHydrogen);
            var alcohol = hydroxyl();
            var mixture =
                reverse
                    ? new StereoMolecule[] {alcohol, chiral}
                    : new StereoMolecule[] {chiral, alcohol};
            for (var piece : mixture) {
              piece.setFragment(true);
              piece.setHydrogenProtection(protectFragments);
            }
            try (Canvas c = new Canvas()) {
              var merged = c.area.getMolecule();
              merged.setHydrogenProtection(protectCombined);
              c.area.setFragments(mixture);
              assertEquals(8, merged.getAllAtoms());
              assertEquals(5, chiral.getAllAtoms());
              assertEquals(3, alcohol.getAllAtoms());
              assertEquals(1, chiral.getAtomMapNo(0));
              assertEquals(10, alcohol.getAtomMapNo(0));
              if (!c.layout()) continue;
              if (PIN) {
                // With both H policies off, the layout loses coordinate correspondence.
                boolean different = false;
                for (int a = 0; a < merged.getAllAtoms(); a++) {
                  int id = merged.getAtomMapNo(a);
                  var part = id < 10 ? chiral : alcohol;
                  int b = byMap(part, id);
                  if (Math.abs(merged.getAtomX(a) - part.getAtomX(b)) > 1e-7
                      || Math.abs(merged.getAtomY(a) - part.getAtomY(b)) > 1e-7) different = true;
                }
                assertTrue(different);
                return;
              }
              assertSame(merged, c.area.getMolecule());
              assertSame(mixture[0], c.area.getFragments()[0]);
              assertSame(mixture[1], c.area.getFragments()[1]);
              assertEquals(protectCombined ? 8 : wedgeToHydrogen ? 7 : 6, merged.getAllAtoms());
              assertEquals(protectFragments || wedgeToHydrogen ? 5 : 4, chiral.getAllAtoms());
              assertEquals(protectFragments ? 3 : 2, alcohol.getAllAtoms());
              for (var piece : new StereoMolecule[] {merged, alcohol}) {
                boolean protectedH = piece == merged ? protectCombined : protectFragments;
                assertEquals(
                    protectedH ? 0 : Molecule.cAtomQFNot0Hydrogen,
                    piece.getAtomQueryFeatures(byMap(piece, 11)) & Molecule.cAtomQFHydrogen);
              }
              for (int i = 0; i < merged.getAllAtoms(); i++) {
                int id = merged.getAtomMapNo(i);
                if (protectCombined
                    && !protectFragments
                    && (id == 10 || id == 1 && !wedgeToHydrogen)) {
                  // Only the merged graph retains this H. Its vector from the parent
                  // must be transformed by the same positive scale as a heavy bond.
                  int root = byMap(merged, id == 10 ? 11 : 2);
                  int end = byMap(merged, id == 10 ? 12 : 3);
                  double unitX = merged.getAtomX(end) - merged.getAtomX(root);
                  assertTrue(unitX > 0);
                  assertEquals(
                      id == 10 ? -2 * unitX : 0, merged.getAtomX(i) - merged.getAtomX(root), 1e-7);
                  assertEquals(
                      id == 10 ? 0 : -unitX, merged.getAtomY(i) - merged.getAtomY(root), 1e-7);
                } else {
                  var part = id < 10 ? chiral : alcohol;
                  int j = byMap(part, id);
                  assertEquals(part.getAtomX(j), merged.getAtomX(i), 1e-7);
                  assertEquals(part.getAtomY(j), merged.getAtomY(i), 1e-7);
                }
              }
            }
          }
  }
}
