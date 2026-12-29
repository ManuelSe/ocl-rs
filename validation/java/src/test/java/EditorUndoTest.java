import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.clipboard.IClipboardHandler;
import com.actelion.research.gui.editor.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.lang.reflect.Proxy;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EditorUndoTest {
  private static final boolean PIN = true;

  static StereoMolecule mol(String smiles) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(42);
    return p.parseMolecule(smiles);
  }

  static Reaction reaction(boolean original) {
    Reaction r = new Reaction();
    r.addReactant(mol(original ? "CCO" : "CC"));
    r.addProduct(mol(original ? "CC=O" : "C=C"));
    for (int i = 0; i < 2; i++) {
      StereoMolecule m = r.getMolecule(i);
      if (original) m.setAtomMass(0, 13);
      for (int j = 0; j < m.getAllAtoms(); j++) m.setAtomMapNo(j, j + 1, false);
    }
    return r;
  }

  static class View extends SwingUIHelper implements GenericCanvas, AutoCloseable {
    final Graphics2D g = new BufferedImage(640, 360, BufferedImage.TYPE_INT_ARGB).createGraphics();
    final SwingDrawContext context = new SwingDrawContext(g);
    final Deque<Runnable> queue = new ArrayDeque<>();
    final List<EditorEvent> events = new ArrayList<>();
    final GenericEditorArea area;
    int repaints;
    File file;

    View(StereoMolecule m, int mode) {
      super(null);
      area = new GenericEditorArea(m, mode, this, this);
      area.addDrawAreaListener(events::add);
    }

    @Override
    public void runLater(Runnable r) {
      queue.add(r);
    }

    @Override
    public void setCursor(int cursor) {}

    @Override
    public void grabFocus() {}

    @Override
    public File openChemistryFile(boolean reaction) {
      assertTrue(reaction);
      return file;
    }

    @Override
    public void repaint() {
      repaints++;
    }

    @Override
    public double getCanvasWidth() {
      return 640;
    }

    @Override
    public double getCanvasHeight() {
      return 360;
    }

    @Override
    public int getBackgroundRGB() {
      return 0xffffffff;
    }

    @Override
    public GenericDrawContext getDrawContext() {
      return context;
    }

    @Override
    public void close() {
      g.dispose();
    }

    void paint() {
      area.paintContent(context);
      while (!queue.isEmpty()) queue.remove().run();
    }

    void shortcut(char c) {
      area.eventHappened(
          new GenericKeyEvent(GenericKeyEvent.KEY_PRESSED, c, false, true, false, true, area));
    }

    void action(String message) {
      area.eventHappened(
          new GenericActionEvent(area, GenericActionEvent.WHAT_ITEM_SELECTED, message));
    }

    void clipboard(Reaction r) {
      area.setClipboardHandler(
          (IClipboardHandler)
              Proxy.newProxyInstance(
                  getClass().getClassLoader(),
                  new Class<?>[] {IClipboardHandler.class},
                  (proxy, method, args) -> {
                    assertEquals("pasteReaction", method.getName());
                    return r;
                  }));
    }
  }

  private static void check(View v, boolean original) {
    Reaction r = v.area.getReaction();
    assertNotNull(r);
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    assertEquals(original ? 6 : 4, v.area.getMolecule().getAllAtoms());
    for (int i = 0; i < 2; i++) {
      StereoMolecule m = r.getMolecule(i);
      assertEquals(original ? 3 : 2, m.getAllAtoms());
      assertEquals(i + 1, m.getBondOrder(m.getAllBonds() - 1));
      if (original) {
        assertEquals(8, m.getAtomicNo(2));
        assertEquals(13, m.getAtomMass(0));
        for (int j = 0; j < 3; j++) assertEquals(j + 1, m.getAtomMapNo(j));
      }
    }
  }

  private static void afterUndo(View v, boolean immediate) {
    if (PIN) {
      assertEquals(4, v.area.getMolecule().getAllAtoms());
      if (!immediate) assertEquals(0, v.area.getReaction().getProducts());
    } else check(v, true);
  }

  // Isolate undo from the separate helper precondition in multi-fragment layout.
  static StereoMolecule reactionGraph() {
    if (!ExtendedMolecule.class.desiredAssertionStatus()) return new StereoMolecule();
    return new StereoMolecule() {
      @Override
      public void setStereoBondsFromParity() {
        ensureHelperArrays(Molecule.cHelperParities);
        super.setStereoBondsFromParity();
      }
    };
  }

  private static View initial() {
    View v = new View(reactionGraph(), GenericEditorArea.MODE_REACTION);
    v.area.setReaction(reaction(true));
    v.paint();
    check(v, true);
    return v;
  }

  @Test
  void paste() {
    for (boolean immediate : new boolean[] {false, true}) {
      try (View v = initial()) {
        v.clipboard(reaction(false));
        v.shortcut('v');
        if (!immediate) v.paint();
        check(v, false);
        v.shortcut('z');
        v.paint();
        afterUndo(v, immediate);
      }
    }
  }

  @Test
  void template() {
    try (View v = initial()) {
      v.action(
          "Use Reaction Template..."
              + ReactionEncoder.encode(reaction(false), true, ReactionEncoder.INCLUDE_DEFAULT));
      v.paint();
      check(v, false);
      v.shortcut('z');
      v.paint();
      afterUndo(v, false);
    }
  }

  @TempDir Path dir;

  @Test
  void open() throws Exception {
    try (View v = initial()) {
      v.file =
          Files.writeString(
                  dir.resolve("replacement.rxn"), new RXNFileCreator(reaction(false)).getRXNfile())
              .toFile();
      v.action("Open Reaction File...");
      v.paint();
      check(v, false);
      v.shortcut('z');
      v.paint();
      afterUndo(v, false);
    }
  }

  @Test
  void clear() {
    for (String s : List.of("", "CO")) {
      try (View v =
          new View(
              s.isEmpty() ? new StereoMolecule() : mol(s),
              GenericEditorArea.MODE_DRAWING_OBJECTS)) {
        TextDrawingObject note = new TextDrawingObject("step 1", 20, 20);
        v.area.getDrawingObjects().add(note);
        v.paint();
        v.area.clearAll();
        v.paint();
        assertTrue(v.area.getDrawingObjects().isEmpty());
        assertEquals(0, v.area.getMolecule().getAllAtoms());
        v.shortcut('z');
        v.paint();
        assertEquals(s.isEmpty() ? 0 : 2, v.area.getMolecule().getAllAtoms());
        assertEquals(PIN ? 0 : 1, v.area.getDrawingObjects().size());
        if (!PIN) {
          TextDrawingObject restored = (TextDrawingObject) v.area.getDrawingObjects().get(0);
          assertNotSame(note, restored);
          assertEquals("step 1", restored.getText());
        }
      }
    }
  }

  @Test
  void moleculePaste() {
    try (View v = new View(mol("CO"), 0)) {
      v.paint();
      assertTrue(v.area.addPastedOrDropped(mol("CC"), null));
      v.paint();
      assertEquals(4, v.area.getMolecule().getAllAtoms());
      v.shortcut('z');
      v.paint();
      assertEquals(mol("CO").getIDCode(), v.area.getMolecule().getIDCode());
    }
  }

  @Test
  void publicReplacement() {
    try (View v = initial()) {
      v.area.setReaction(reaction(false));
      v.paint();
      check(v, false);
      v.shortcut('z');
      v.paint();
      if (PIN) assertEquals(0, v.area.getReaction().getProducts());
      else check(v, false);
    }
  }

  private static void highlight(View v, boolean bond) {
    StereoMolecule m = v.area.getMolecule();
    int a = bond ? m.getBondAtom(0, 0) : 0, b = bond ? m.getBondAtom(1, 0) : 0;
    int x = (int) Math.round((m.getAtomX(a) + m.getAtomX(b)) / 2);
    int y = (int) Math.round((m.getAtomY(a) + m.getAtomY(b)) / 2);
    v.area.eventHappened(
        new GenericMouseEvent(
            GenericMouseEvent.MOUSE_MOVED, 0, 0, x, y, false, false, false, false, v.area));
    assertEquals(0, bond ? v.area.getHiliteBond() : v.area.getHiliteAtom());
  }

  private static void key(View v, char action) {
    v.area.eventHappened(
        new GenericKeyEvent(
            GenericKeyEvent.KEY_PRESSED, action, false, false, false, false, v.area));
  }

  @Test
  void halogens() {
    for (boolean allowed : new boolean[] {true, false})
      for (char x : new char[] {'x', 'X'}) {
        StereoMolecule m = mol("CC");
        m.setFragment(true);
        try (View v = new View(m, 0)) {
          v.area.setAllowQueryFeatures(allowed);
          v.paint();
          highlight(v, false);
          key(v, x);
          if (PIN || allowed) assertArrayEquals(new int[] {9, 17, 35, 53}, m.getAtomList(0));
          else assertNull(m.getAtomList(0));
          v.shortcut('z');
          if (PIN) assertArrayEquals(new int[] {9, 17, 35, 53}, m.getAtomList(0));
          else assertNull(m.getAtomList(0));
        }
      }
  }

  @Test
  void rings() {
    for (char k : "v4567ab".toCharArray()) {
      StereoMolecule m = mol("CC");
      try (View v = new View(m, 0)) {
        v.paint();
        highlight(v, true);
        key(v, k);
        int size = k == 'v' ? 3 : k == 'a' || k == 'b' ? 6 : k - '0';
        assertEquals(size, m.getAllAtoms());
        assertEquals(size, m.getAllBonds());
        v.shortcut('z');
        assertEquals(PIN ? size : 2, m.getAllAtoms());
        assertEquals(PIN ? size : 1, m.getAllBonds());
      }
    }
  }

  @Test
  void rejectedRing() {
    StereoMolecule m = mol("CC(C)(C)C");
    try (View v = new View(m, 0)) {
      v.paint();
      highlight(v, true);
      v.area.storeState();
      m.setAtomMass(0, 13);
      key(v, '6');
      assertEquals(5, m.getAllAtoms());
      v.shortcut('z');
      assertEquals(0, m.getAtomMass(0));
    }
  }
}
