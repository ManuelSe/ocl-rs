import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.JChemistryView;
import com.actelion.research.gui.editor.GenericEditorArea;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.*;
import java.awt.*;
import java.awt.event.ActionEvent;
import java.awt.image.BufferedImage;
import java.util.*;
import javax.swing.SwingUtilities;

public class ReviewEditor {
  static final int[] helpers = {
    cHelperNone,
    cHelperNeighbours,
    cHelperRingsSimple,
    cHelperRings,
    cHelperParities,
    cHelperCIP,
    cHelperSymmetrySimple,
    cHelperSymmetryStereoHeterotopicity
  };

  static void check(boolean ok, String message) {
    if (!ok) throw new AssertionError(message);
  }

  static StereoMolecule piece(int base, int[] atoms, int[] x, int[] y) {
    var m = new StereoMolecule();
    for (int i = 0; i < atoms.length; i++) {
      m.addAtom(atoms[i]);
      m.setAtomMapNo(i, base + i, i == 1);
      m.setAtomX(i, base + x[i]);
      m.setAtomY(i, y[i]);
    }
    return m;
  }

  // Priorities Br > Cl > F > N. With y down, Br toward us gives R.
  static StereoMolecule tetra(int sign, int mirror) {
    var m =
        piece(
            10,
            new int[] {6, 35, 17, 9, 7},
            new int[] {0, mirror, 0, -mirror, 0},
            new int[] {0, 0, 1, 0, -1});
    m.setAtomMass(0, 13);
    m.setAtomCharge(4, 1);
    m.addBond(0, 1, sign > 0 ? cBondTypeUp : sign < 0 ? cBondTypeDown : cBondTypeSingle);
    for (int i = 2; i < 5; i++) m.addBond(0, i, cBondTypeSingle);
    return m;
  }

  static StereoMolecule alkene(int side) {
    var m = piece(20, new int[] {9, 6, 6, 17}, new int[] {-1, 0, 2, 3}, new int[] {1, 0, 0, side});
    m.addBond(0, 1, cBondTypeSingle);
    m.addBond(1, 2, cBondTypeDouble);
    m.addBond(2, 3, cBondTypeSingle);
    return m;
  }

  static StereoMolecule hydrogen(int isotope) {
    var m =
        piece(
            1, new int[] {1, 6, 35, 17, 9}, new int[] {0, 0, 1, 0, -1}, new int[] {-1, 0, 0, 1, 0});
    m.setAtomMass(0, isotope);
    m.addBond(1, 0, cBondTypeSingle);
    m.addBond(1, 2, cBondTypeUp);
    m.addBond(1, 3, cBondTypeSingle);
    m.addBond(1, 4, cBondTypeSingle);
    return m;
  }

  static StereoMolecule salt() {
    var m = piece(30, new int[] {17}, new int[] {0}, new int[] {0});
    m.setAtomCharge(0, -1);
    m.setAtomMass(0, 37);
    return m;
  }

  static StereoMolecule[] parts(int sign, int mirror, int level, boolean reverse) {
    var t = tetra(sign, mirror);
    var a = alkene(mirror);
    var s = salt();
    var result = reverse ? new StereoMolecule[] {s, a, t} : new StereoMolecule[] {t, a, s};
    for (var m : result) if (level != 0) m.ensureHelperArrays(level);
    return result;
  }

  // Work on a separate graph, invalidate cached CIP and recompute from the bonds.
  static void verify(StereoMolecule graph, int sign, int mirror, StereoMolecule... expected) {
    var m = new StereoMolecule(graph);
    m.invalidateHelperArrays(cHelperAll);
    m.ensureHelperArrays(cHelperCIP);
    int[] index = new int[32];
    Arrays.fill(index, -1);
    int atoms = 0, bonds = 0;
    for (var part : expected) {
      atoms += part.getAllAtoms();
      bonds += part.getAllBonds();
    }
    check(m.getAllAtoms() == atoms && m.getAllBonds() == bonds, "size");
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int map = m.getAtomMapNo(i);
      check(map > 0 && map < index.length && index[map] < 0, "map");
      index[map] = i;
    }
    for (var p : expected) {
      int first = p.getAtomMapNo(0);
      for (int i = 0; i < p.getAllAtoms(); i++) {
        int j = index[p.getAtomMapNo(i)];
        check(
            j >= 0
                && m.getAtomicNo(j) == p.getAtomicNo(i)
                && m.getAtomMass(j) == p.getAtomMass(i)
                && m.getAtomCharge(j) == p.getAtomCharge(i)
                && m.isAutoMappedAtom(j) == p.isAutoMappedAtom(i),
            "atom");
      }
      for (int b = 0; b < p.getAllBonds(); b++) {
        int i = index[p.getAtomMapNo(p.getBondAtom(0, b))],
            j = index[p.getAtomMapNo(p.getBondAtom(1, b))];
        int bond = m.getBond(i, j);
        check(bond >= 0 && m.getBondOrder(bond) == p.getBondOrder(b), "edge");
        if (p.getBondOrder(b) == 2)
          check(
              m.getBondCIPParity(bond) == (mirror > 0 ? cBondCIPParityZorM : cBondCIPParityEorP),
              "alkene");
      }
      if (first == 1) {
        check(
            m.getAtomCIPParity(index[2]) == cAtomCIPParityRorM,
            "hydrogen CIP=" + m.getAtomCIPParity(index[2]));
        // A CIP match alone can miss an exchange with a spectator atom.
        double x = m.getAtomX(index[2]), y = m.getAtomY(index[2]), scale = m.getAtomX(index[3]) - x;
        check(scale > 0, "scale");
        for (int i = 0; i < p.getAllAtoms(); i++) {
          int atom = index[p.getAtomMapNo(i)];
          check(
              Math.abs(m.getAtomX(atom) - x - scale * (p.getAtomX(i) - 1)) < 1e-7
                  && Math.abs(m.getAtomY(atom) - y - scale * p.getAtomY(i)) < 1e-7,
              "hydrogen position");
        }
      }
      if (first == 10) {
        int expectedCip =
            sign == 0
                ? cAtomCIPParityNone
                : sign * mirror > 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP;
        check(m.getAtomCIPParity(index[10]) == expectedCip, "tetrahedral");
        if (sign == 0) check(m.getAtomParity(index[10]) == cAtomParityUnknown, "unspecified");
      }
    }
  }

  static class Canvas implements GenericCanvas, AutoCloseable {
    final Graphics2D g = new BufferedImage(640, 360, BufferedImage.TYPE_INT_ARGB).createGraphics();
    final GenericDrawContext context = new SwingDrawContext(g);
    final GenericEditorArea area =
        new GenericEditorArea(
            new StereoMolecule(),
            0,
            new SwingUIHelper(null) {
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
      g.dispose();
    }
  }

  static void editor(
      StereoMolecule[] input, int sign, int mirror, StereoMolecule[] expected, boolean prepare) {
    try (var c = new Canvas()) {
      c.area.setFragments(input);
      if (prepare) c.area.getMolecule().ensureHelperArrays(cHelperCIP);
      verify(c.area.getMolecule(), sign, mirror, expected);
      for (int n = 0; n < 2; n++) {
        c.area.paintContent(c.context);
        for (int i = 0; i < expected.length; i++)
          verify(c.area.getFragments()[i], sign, mirror, expected[i]);
        verify(c.area.getMolecule(), sign, mirror, expected);
      }
    }
  }

  static JChemistryView view() {
    var v = new JChemistryView(ExtendedDepictor.TYPE_MOLECULES, 0, 0);
    v.setSize(530, 250);
    return v;
  }

  static void paint(JChemistryView v) {
    var g = new BufferedImage(530, 250, BufferedImage.TYPE_INT_ARGB).createGraphics();
    try {
      v.paintComponent(g);
    } finally {
      g.dispose();
    }
  }

  static StereoMolecule copy(JChemistryView v) {
    return com.actelion.research.gui.clipboard.ClipboardHandler.capture(
        () ->
            v.actionPerformed(new ActionEvent(v, ActionEvent.ACTION_PERFORMED, "Copy Molecules")));
  }

  static void copied(
      StereoMolecule[] input, int sign, int mirror, StereoMolecule[] expected, boolean painted) {
    var v = view();
    v.setBackground(Color.WHITE);
    v.setForeground(Color.BLACK);
    v.setContent(input);
    if (painted) paint(v);
    StereoMolecule m = copy(v);
    for (int i = 0; i < input.length; i++) verify(input[i], sign, mirror, expected[i]);
    verify(m, sign, mirror, expected);
    if (input.length > 1) check(m != input[0], "alias");
  }

  static void state(int variant) {
    var v = view();
    if (variant == 0) v.setEnabled(false);
    v.setContent(parts(1, 1, 0, false));
    if (variant == 1) {
      v.setForeground(null);
      v.setBackground(null);
    } else {
      v.setForeground(Color.WHITE);
      v.setBackground(Color.BLACK);
    }
    paint(v);
    check(v.getMoleculeBounds(2) != null && v.getMoleculeBounds(3) == null, "upper bound");
    if (variant == 2) check(v.getMoleculeBounds(-2) == null, "lower bound");
    v.setEnabled(!v.isEnabled());
    paint(v);
    verify(copy(v), 1, 1, parts(1, 1, 0, false));
  }

  static final Map<String, Integer> totals = new TreeMap<>();

  static void run(String test, Runnable task) {
    String result = "pass";
    try {
      task.run();
    } catch (AssertionError | RuntimeException ex) {
      result =
          ex.getClass().getSimpleName()
              + "/"
              + (ex instanceof AssertionError && ex.getMessage() != null
                  ? ex.getMessage()
                  : ex.getStackTrace()[0].getMethodName());
    }
    totals.merge(test + " " + result, 1, Integer::sum);
  }

  public static void main(String[] args) throws Exception {
    check(GraphicsEnvironment.isHeadless(), "headless only");
    boolean useEditor = args[0].equals("editor");
    check(useEditor || args[0].equals("view"), "editor or view");
    SwingUtilities.invokeAndWait(
        () -> {
          for (int level : helpers)
            for (int sign : new int[] {-1, 0, 1})
              for (int mirror : new int[] {-1, 1})
                for (boolean reverse : new boolean[] {false, true}) {
                  var expected = parts(sign, mirror, 0, reverse);
                  for (var part : expected) verify(part, sign, mirror, part);
                  if (useEditor)
                    run(
                        "editor " + level,
                        () ->
                            editor(
                                parts(sign, mirror, level, reverse),
                                sign,
                                mirror,
                                expected,
                                false));
                  else
                    for (boolean painted : new boolean[] {false, true})
                      run(
                          "copy " + painted,
                          () ->
                              copied(
                                  parts(sign, mirror, level, reverse),
                                  sign,
                                  mirror,
                                  expected,
                                  painted));
                }
          for (int isotope : new int[] {0, 2, 3})
            for (int level : helpers)
              for (boolean prepare : new boolean[] {false, true}) {
                var expected = new StereoMolecule[] {hydrogen(isotope), salt()};
                var input = new StereoMolecule[] {hydrogen(isotope), salt()};
                verify(expected[0], 1, 1, expected[0]);
                if (level != 0) input[0].ensureHelperArrays(level);
                run(
                    "H " + isotope + " " + prepare,
                    () -> {
                      if (useEditor) editor(input, 1, 1, expected, prepare);
                      else copied(input, 1, 1, expected, prepare);
                    });
              }
          for (int sign : new int[] {-1, 0, 1})
            run(
                "single",
                () -> {
                  var source = tetra(sign, 1);
                  var expected = tetra(sign, 1);
                  if (useEditor)
                    try (var c = new Canvas()) {
                      c.area.setMolecule(source);
                      c.area.paintContent(c.context);
                      verify(c.area.getMolecule(), sign, 1, expected);
                    }
                  else
                    copied(
                        new StereoMolecule[] {source},
                        sign,
                        1,
                        new StereoMolecule[] {expected},
                        true);
                });
          if (!useEditor)
            for (int i = 0; i < 3; i++) {
              int k = i;
              run("state " + k, () -> state(k));
            }
        });
    totals.forEach((k, v) -> System.out.println(k + " " + v));
    check(totals.keySet().stream().allMatch(k -> k.endsWith(" pass")), "contract failed");
  }
}
