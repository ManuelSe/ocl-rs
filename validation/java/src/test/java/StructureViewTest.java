import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.*;
import com.actelion.research.gui.clipboard.IClipboardHandler;
import java.awt.Color;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.lang.reflect.Proxy;
import java.util.*;
import javax.swing.SwingUtilities;
import org.junit.jupiter.api.Test;

class StructureViewTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  private static Canonizer pose(boolean vertical) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    m.setAtomX(1, vertical ? 0 : 1.5);
    m.setAtomY(1, vertical ? 1.5 : 0);
    return new Canonizer(m);
  }

  private static void paint(JStructureView view) {
    view.setSize(320, 200);
    view.setBackground(Color.WHITE);
    view.setForeground(Color.BLACK);
    var g = new BufferedImage(320, 200, BufferedImage.TYPE_INT_ARGB).createGraphics();
    try {
      view.paintComponent(g);
    } finally {
      g.dispose();
    }
  }

  private static void direction(StereoMolecule m, boolean vertical) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(vertical ? 0 : 1.5, Math.abs(m.getAtomX(1) - m.getAtomX(0)), 1e-6);
    assertEquals(vertical ? 1.5 : 0, Math.abs(m.getAtomY(1) - m.getAtomY(0)), 1e-6);
  }

  @Test
  void coordinates() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          var a = pose(false);
          var b = pose(true);
          assertEquals(a.getIDCode(), b.getIDCode());
          assertNotEquals(a.getEncodedCoordinates(), b.getEncodedCoordinates());
          for (boolean combined : new boolean[] {true, false}) {
            JStructureView v = new JStructureView(0, 0);
            List<StereoMolecule> events = new ArrayList<>();
            StructureListener listener = m -> events.add(new StereoMolecule(m));
            v.addStructureListener(listener);
            v.setIDCode(a.getIDCode(), a.getEncodedCoordinates());
            direction(v.getMolecule(), false);
            paint(v);
            if (combined) v.setIDCode(b.getIDCode() + " " + b.getEncodedCoordinates());
            else v.setIDCode(b.getIDCode(), b.getEncodedCoordinates());
            direction(v.getMolecule(), !PIN);
            v.setIDCode(b.getIDCode(), b.getEncodedCoordinates());
            assertEquals(PIN ? 1 : 2, events.size());
            direction(events.get(0), false);
            if (!PIN) direction(events.get(1), true);
            paint(v);
            double dy = Math.abs(v.getDepictor().getAtomY(0) - v.getDepictor().getAtomY(1));
            assertEquals(!PIN, dy > 1);
            v.removeStructureListener(listener);
            v.setIDCode(null);
            assertEquals(0, v.getMolecule().getAllAtoms());
            assertEquals(PIN ? 1 : 2, events.size());
          }
        });
  }

  @Test
  void clear() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (String code : new String[] {null, ""})
            for (boolean changed : new boolean[] {true, false}) {
              JStructureView v = new JStructureView(molecule("NCO"), 0, 0);
              if (changed) v.structureChanged(molecule("OCC"));
              List<Integer> sizes = new ArrayList<>();
              v.addStructureListener(m -> sizes.add(m.getAllAtoms()));
              v.setIDCode(code);
              v.setIDCode(code);
              assertEquals(PIN ? 3 : 0, v.getMolecule().getAllAtoms());
              assertEquals(PIN ? List.of() : List.of(0), sizes);
            }
        });
  }

  private static MouseEvent mouse(JStructureView v, int type, int x, int y) {
    return new MouseEvent(
        v,
        type,
        1,
        InputEvent.BUTTON1_DOWN_MASK | InputEvent.ALT_DOWN_MASK,
        x,
        y,
        1,
        false,
        MouseEvent.BUTTON1);
  }

  private static void select(JStructureView v, int x, int y) {
    v.mousePressed(mouse(v, MouseEvent.MOUSE_PRESSED, x - 3, y - 3));
    try {
      v.mouseDragged(mouse(v, MouseEvent.MOUSE_DRAGGED, x + 3, y + 3));
    } finally {
      v.mouseReleased(mouse(v, MouseEvent.MOUSE_RELEASED, x + 3, y + 3));
    }
  }

  @Test
  void staleSelection() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JStructureView v = new JStructureView(molecule("CC"), 0, 0);
          v.setSelectable(true);
          paint(v);
          v.structureChanged(molecule("O"), null);
          paint(v);
          if (PIN) assertThrows(NullPointerException.class, () -> select(v, 10, 10));
          else {
            assertNull(v.getDepictor());
            select(v, 10, 10);
            assertFalse(v.getMolecule().isSelectedAtom(0));
          }
        });
  }

  @Test
  void selection() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JStructureView v = new JStructureView(molecule("CCO"), 0, 0);
          v.setSelectable(true);
          assertEquals(AbstractDepictor.cDModeHiliteAllQueryFeatures, v.getDisplayMode());
          v.setDisplayMode(AbstractDepictor.cDModeShowMapping);
          assertEquals(AbstractDepictor.cDModeShowMapping, v.getDisplayMode());
          v.setFactorTextSize(1.1);
          v.setAtomText(new String[] {"A", null, null});
          v.setChiralDrawPosition(AbstractDepictor.cModeChiralTextBelowMolecule);
          v.setAtomHighlightColors(new int[] {0xff123456, 0, 0}, new float[] {0.5f, 0, 0});
          v.setDisableBorder(true);
          paint(v);
          var d = v.getDepictor();
          assertSame(v.getDisplayMolecule(), d.getMolecule());
          select(v, (int) d.getAtomX(0), (int) d.getAtomY(0));
          assertTrue(v.getMolecule().isSelectedAtom(0));
          assertFalse(v.getMolecule().isSelectedAtom(1));
        });
  }

  private static void command(JStructureView v, String name) {
    v.actionPerformed(new ActionEvent(v, ActionEvent.ACTION_PERFORMED, name));
  }

  @Test
  void clipboard() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          for (boolean allow : new boolean[] {true, false})
            for (boolean fragment : new boolean[] {true, false}) {
              StereoMolecule source = molecule("[15NH4+]");
              source.setFragment(fragment);
              StereoMolecule display = molecule("CCO");
              JStructureView v = new JStructureView(source, display, 0, 0);
              assertNotSame(source, v.getMolecule());
              assertSame(display, v.getDisplayMolecule());
              List<String> calls = new ArrayList<>();
              IClipboardHandler handler =
                  (IClipboardHandler)
                      Proxy.newProxyInstance(
                          getClass().getClassLoader(),
                          new Class<?>[] {IClipboardHandler.class},
                          (proxy, method, args) -> {
                            calls.add(method.getName());
                            if (method.getName().equals("copyMolecule")) {
                              var copied = (StereoMolecule) args[0];
                              assertEquals(1, copied.getAllAtoms());
                              assertEquals(15, copied.getAtomMass(0));
                              assertEquals(1, copied.getAtomCharge(0));
                              return true;
                            }
                            assertEquals("pasteMolecule", method.getName());
                            assertEquals(true, args[0]);
                            assertEquals(
                                allow
                                    ? SmilesParser.SMARTS_MODE_GUESS
                                    : fragment
                                        ? SmilesParser.SMARTS_MODE_IS_SMARTS
                                        : SmilesParser.SMARTS_MODE_IS_SMILES,
                                args[1]);
                            StereoMolecule next = molecule("CN");
                            next.setFragment(!fragment);
                            return next;
                          });
              v.setClipboardHandler(handler);
              assertSame(handler, v.getClipboardHandler());
              assertFalse(v.isEditable());
              command(v, "Paste Structure");
              assertTrue(calls.isEmpty());
              command(v, "Copy Structure");
              v.setEditable(true);
              v.setAllowFragmentStatusChangeOnPasteOrDrop(allow);
              v.setEnabled(false);
              assertFalse(v.canDrop());
              v.setEnabled(true);
              assertTrue(v.canDrop());
              command(v, "Paste Structure");
              assertEquals(List.of("copyMolecule", "pasteMolecule"), calls);
              assertEquals(allow ? !fragment : fragment, v.getMolecule().isFragment());
              assertSame(v.getMolecule(), v.getDisplayMolecule());
              assertEquals(2, v.getMolecule().getAllAtoms());
              command(v, "Clear Structure");
              assertEquals(0, v.getMolecule().getAllAtoms());
            }
        });
  }

  @Test
  void duplicate() throws Exception {
    SwingUtilities.invokeAndWait(
        () -> {
          JStructureView v = new JStructureView(0, 0);
          List<Integer> sizes = new ArrayList<>();
          v.addStructureListener(m -> sizes.add(m.getAllAtoms()));
          String id = molecule("CO").getIDCode();
          v.setIDCode(id);
          v.setIDCode(id);
          v.getMolecule().setFragment(true);
          v.structureChanged();
          v.setIDCode(id);
          assertFalse(v.getMolecule().isFragment());
          assertEquals(List.of(2, 2, 2), sizes);
        });
  }
}
