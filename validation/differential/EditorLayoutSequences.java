import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.clipboard.IClipboardHandler;
import com.actelion.research.gui.editor.GenericEditorArea;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.lang.reflect.Proxy;
import java.util.Map;
import java.util.TreeMap;
import javax.swing.SwingUtilities;

/** Offscreen editor inputs with the same mapped center on each side of the arrow. */
public final class EditorLayoutSequences extends SwingUIHelper implements GenericCanvas, AutoCloseable {
  private final Graphics2D g = new BufferedImage(640, 360, BufferedImage.TYPE_INT_ARGB).createGraphics();
  private final GenericDrawContext context = new SwingDrawContext(g);
  private final GenericEditorArea editor = new GenericEditorArea(new StereoMolecule(), 0, this, this);

  EditorLayoutSequences() { super(null); }
  public void runLater(Runnable r) {}
  public void repaint() {}
  public void grabFocus() {}
  public void setCursor(int cursor) {}
  public double getCanvasWidth() { return 640; }
  public double getCanvasHeight() { return 360; }
  public int getBackgroundRGB() { return -1; }
  public GenericDrawContext getDrawContext() { return context; }
  public void close() { g.dispose(); }

  private static final int[] elements = {1, 6, 35, 17, 9};
  private static final int[] x = {0, 0, 1, 0, -1}, y = {-1, 0, 0, 1, 0};
  private static final Map<String, Integer> failures = new TreeMap<>();
  private static int workflows;

  private static void require(boolean valid, String label) {
    if (!valid) throw new IllegalStateException(label);
  }

  private static StereoMolecule center(int isotope, int direction, int helpers) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 5; i++) {
      m.addAtom(elements[i]);
      m.setAtomMapNo(i, i + 1, i == 1);
      m.setAtomX(i, x[i]);
      m.setAtomY(i, y[i]);
    }
    m.setAtomMass(0, isotope);
    int wedge = direction == 0 ? cBondTypeSingle : direction > 0 ? cBondTypeUp : cBondTypeDown;
    for (int i : new int[] {0, 2, 3, 4}) m.addBond(1, i, i == 2 ? wedge : cBondTypeSingle);
    if (helpers != 0) m.ensureHelperArrays(helpers);
    return m;
  }

  private static Reaction pair(int isotope, int direction, int helpers) {
    Reaction r = new Reaction();
    r.addReactant(center(isotope, direction, helpers));
    r.addProduct(center(isotope, -direction, helpers));
    return r;
  }

  private static void verify(StereoMolecule graph, ReactionArrow arrow, int isotope, int direction, int side) {
    StereoMolecule m = new StereoMolecule(graph);
    m.invalidateHelperArrays(cHelperAll);
    m.ensureHelperArrays(cHelperCIP);
    int seen = 0;
    for (int atom = 0; atom < m.getAllAtoms(); atom++) {
      if (m.getAtomicNo(atom) != 6) continue;
      boolean product = arrow.isOnProductSide(m.getAtomX(atom), m.getAtomY(atom));
      int bit = product ? 2 : 1;
      require((bit & seen) == 0, "duplicate side");
      seen |= bit;
      // Br > Cl > F > H. Screen y points down. Br toward the viewer on the right gives R.
      int sign = product ? -direction : direction;
      int cip = sign == 0 ? cAtomCIPParityNone : sign > 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP;
      require(m.getAtomCIPParity(atom) == cip, "configuration");
      require(m.getAllConnAtoms(atom) == 4 && m.getAtomMapNo(atom) == 2 && m.isAutoMappedAtom(atom), "center");
      int[] index = {-1, atom, -1, -1, -1};
      for (int i = 0; i < 4; i++) {
        int other = m.getConnAtom(atom, i), map = m.getAtomMapNo(other) - 1;
        require(map >= 0 && map < 5 && index[map] == -1, "mapping");
        require(m.getAtomicNo(other) == elements[map] && m.getAtomMass(other) == (map == 0 ? isotope : 0)
            && m.getAtomCharge(other) == 0 && !m.isAutoMappedAtom(other), "substituent");
        require(m.getBondOrder(m.getConnBond(atom, i)) == 1, "order");
        index[map] = other;
      }
      double scale = m.getAtomX(index[2]) - m.getAtomX(atom);
      require(scale > 0, "scale");
      for (int i = 0; i < 5; i++)
        require(Math.abs(m.getAtomX(index[i]) - m.getAtomX(atom) - scale * x[i]) < 1e-7
            && Math.abs(m.getAtomY(index[i]) - m.getAtomY(atom) - scale * y[i]) < 1e-7, "coordinates");
    }
    require(seen == side && m.getAllAtoms() == 5 * Integer.bitCount(side), "roles");
  }

  private void key(char ch) {
    editor.eventHappened(new GenericKeyEvent(GenericKeyEvent.KEY_PRESSED, ch, false, true, false, true, editor));
  }

  private void paste(Reaction replacement) {
    editor.setClipboardHandler((IClipboardHandler) Proxy.newProxyInstance(
        getClass().getClassLoader(), new Class<?>[] {IClipboardHandler.class}, (proxy, method, args) -> {
          require(method.getName().equals("pasteReaction"), "clipboard");
          return replacement;
        }));
    key('v');
  }

  private void run(String action, int isotope, int direction, int helpers, boolean prepare) {
    editor.setReaction(pair(isotope, direction, helpers));
    if (prepare) editor.getMolecule().ensureHelperArrays(cHelperCIP);
    if (!action.startsWith("pending")) editor.paintContent(context);
    boolean note = action.equals("clear") || action.startsWith("paste");
    if (note) {
      TextDrawingObject text = new TextDrawingObject("keep", 20, 20);
      text.setDeletable(false);
      editor.getDrawingObjects().add(text);
    }
    switch (action) {
      case "clear", "pendingClear", "pendingUndo" -> {
        editor.clearAll();
        if (!action.equals("pendingUndo")) {
          editor.paintContent(context);
          require(editor.getMolecule().getAllAtoms() == 0 && editor.getReaction().getMolecules() == 0, "stale");
        }
        key('z');
      }
      case "paste", "pasteUndo" -> {
        paste(pair(3, -direction, cHelperNeighbours));
        if (action.equals("paste")) editor.paintContent(context);
        key('z');
      }
      case "load" -> { }
      default -> throw new IllegalArgumentException(action);
    }
    for (int pass = 0; pass < 2; pass++) {
      editor.paintContent(context);
      Reaction r = editor.getReactionAndDrawings();
      require(r.getReactants() == 1 && r.getProducts() == 1, "partition");
      var list = r.getDrawingObjects();
      require(list.size() == (note ? 2 : 1), "annotations");
      var arrow = (ReactionArrow) list.get(0);
      verify(r.getReactant(0), arrow, isotope, direction, 1);
      verify(r.getProduct(0), arrow, isotope, direction, 2);
      verify(editor.getMolecule(), arrow, isotope, direction, 3);
      require(!arrow.isDeletable(), "arrow protection");
      if (note) require(!list.get(1).isDeletable()
          && ((TextDrawingObject) list.get(1)).getText().equals("keep"), "text protection");
    }
    // A failed hit on a protected arrow must leave the original in place before a repaint can replace it.
    var objects = editor.getDrawingObjects();
    var arrow = objects.get(0);
    var rect = arrow.getBoundingRect(context);
    editor.toolChanged(4);
    for (int type : new int[]{GenericMouseEvent.MOUSE_PRESSED, GenericMouseEvent.MOUSE_RELEASED})
      editor.eventHappened(new GenericMouseEvent(type, 1, 1, (int)(rect.x + rect.width / 2),
          (int)(rect.y + rect.height / 2), false, false, false, false, editor));
    require(!objects.isEmpty() && objects.get(0) == arrow, "arrow deletion");
  }

  private static void sweep() {
    for (String action : new String[]{"load", "clear", "pendingClear", "pendingUndo", "paste", "pasteUndo"})
      for (int isotope : new int[]{0, 2})
        for (int direction : new int[]{-1, 0, 1})
          for (int helpers : new int[]{0, cHelperNeighbours, cHelperCIP})
            for (boolean prepare : new boolean[]{false, true}) {
              workflows++;
              try (var view = new EditorLayoutSequences()) {
                view.run(action, isotope, direction, helpers, prepare);
              } catch (RuntimeException | AssertionError ex) {
                String key = ex instanceof IllegalStateException ? ex.getMessage() : ex.getClass().getSimpleName();
                failures.merge(action + "/" + key, 1, Integer::sum);
              }
            }
  }

  public static void main(String[] args) throws Exception {
    if (args.length > 1 || (args.length == 1 && !args[0].equals("observe")))
      throw new IllegalArgumentException("Optional argument is observe");
    SwingUtilities.invokeAndWait(EditorLayoutSequences::sweep);
    System.out.println("workflows=" + workflows + " failures=" + failures);
    if (args.length == 0 && !failures.isEmpty()) throw new AssertionError(failures);
  }
}
