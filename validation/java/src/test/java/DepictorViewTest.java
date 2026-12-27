import static com.actelion.research.chem.AbstractDepictor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.SwingDrawContext;
import java.awt.Color;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

class DepictorViewTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-10;
  private static final int TARGET = cModeInflateToMaxAVBL | 20;

  private static StereoMolecule pair(double x, double y, double length) {
    var m = new StereoMolecule();
    int a = m.addAtom(x, y), b = m.addAtom(x + length, y);
    m.addBond(a, b, Molecule.cBondTypeSingle);
    return m;
  }

  private static class Context extends SwingDrawContext {
    int size = 17, rgb = 0xff123456;
    List<String> labels = new ArrayList<>();
    List<double[]> centers = new ArrayList<>(), lines = new ArrayList<>();

    Context() {
      super(null);
    }

    @Override
    public void setRGB(int value) {
      rgb = value;
    }

    @Override
    public int getRGB() {
      return rgb;
    }

    @Override
    public int getFontSize() {
      return size;
    }

    @Override
    public void setFont(int s, boolean b, boolean i) {
      size = s;
    }

    @Override
    public GenericRectangle getBounds(String s) {
      return new GenericRectangle(0, 0, s.length() * size * .5, size);
    }

    @Override
    public void drawCenteredString(double x, double y, String s) {
      labels.add(s);
      centers.add(new double[] {x, y});
    }

    @Override
    public void drawLine(double x1, double y1, double x2, double y2) {
      lines.add(new double[] {x1, y1, x2, y2});
    }

    @Override
    public void setLineWidth(float w) {}

    @Override
    public int getForegroundRGB() {
      return 0xff000000;
    }

    @Override
    public void fillPolygon(GenericPolygon p) {}
  }

  private static void affine(DepictorTransformation t, double s, double x, double y) {
    assertEquals(s, t.getScaling(), EPS);
    assertEquals(x, t.getOffsetX(), EPS);
    assertEquals(y, t.getOffsetY(), EPS);
  }

  @Test
  void composition() {
    var identity = new DepictorTransformation();
    assertTrue(identity.isVoidTransformation());
    identity.setScaling(2);
    identity.move(4, -6);
    var t = new DepictorTransformation(identity);
    identity.clear();
    assertTrue(identity.isVoidTransformation());
    assertFalse(t.isVoidTransformation());
    affine(t, 2, 4, -6);
    assertTrue(t.toString().contains("4.0,-6.0"));
    var outer = new DepictorTransformation(.5, -3, 5);
    outer.applyTo(t);
    affine(t, 1, -1, 2);
    affine(outer, .5, -3, 5);
    var p = new GenericPoint(-4, 2);
    outer.applyTo(p);
    assertEquals(-5, p.x);
    assertEquals(6, p.y);
    var inv = outer.getInverseTransformation();
    inv.applyTo(p);
    assertEquals(-4, p.x);
    assertEquals(2, p.y);
    inv.applyTo(outer);
    assertTrue(outer.isVoidTransformation());
  }

  @Test
  void selfComposition() {
    for (double s : new double[] {.5, 1, 2, 8}) {
      var t = new DepictorTransformation(s, 3, -5);
      var ref = new DepictorTransformation(t);
      t.applyTo(ref);
      affine(ref, s * s, 3 * (s + 1), -5 * (s + 1));
      t.applyTo(t);
      double factor = PIN ? s * s + 1 : s + 1;
      affine(t, s * s, 3 * factor, -5 * factor);
    }
  }

  @Test
  void coordinateOwnership() {
    var t = new DepictorTransformation(2, 5, -3);
    var r = new GenericRectangle(-1, -2, 4, 7);
    t.applyTo(r);
    assertArrayEquals(new double[] {3, -7, 8, 14}, new double[] {r.x, r.y, r.width, r.height});
    var m = pair(-1, 2, 4);
    m.setAtomZ(0, 2);
    m.setAtomMass(1, 13);
    m.setAtomMapNo(0, 7, false);
    t.applyTo(m);
    assertEquals(3, m.getAtomX(0));
    assertEquals(1, m.getAtomY(0));
    assertEquals(11, m.getAtomX(1));
    assertEquals(2, m.getAtomZ(0));
    assertEquals(13, m.getAtomMass(1));
    assertEquals(7, m.getAtomMapNo(0));
    var label = new TextDrawingObject("H", -1, 2, 8, 1);
    t.applyTo(label);
    assertEquals(16, label.getSize());
    assertTrue(label.isSurroundedBy(new GenericRectangle(3, 1, 0, 0)));
    t.getInverseTransformation().applyTo(label);
    assertEquals(8, label.getSize());
    assertTrue(label.isSurroundedBy(new GenericRectangle(-1, 2, 0, 0)));
  }

  @Test
  void viewport() {
    var v = new GenericRectangle(10, 20, 100, 60);
    for (double x : new double[] {-80, 20, 95})
      for (double y : new double[] {-30, 40, 90})
        for (double w : new double[] {20, 120, 450})
          for (double h : new double[] {15, 80, 200}) {
            var b = new GenericRectangle(x, y, w, h);
            var t = new DepictorTransformation(b, v, 0, 0);
            double s = Math.min(1, Math.min(100 / w, 60 / h));
            double left = Math.max(10, Math.min(110 - w * s, x * s));
            double top = Math.max(20, Math.min(80 - h * s, y * s));
            affine(t, s, left - x * s, top - y * s);
            assertEquals(left, t.transformX(x), EPS);
            assertEquals(top, t.transformY(y), EPS);
            var centered = new DepictorTransformation(b, v, 5, TARGET);
            s = Math.min(4, Math.min(100 / w, 60 / h));
            affine(centered, s, 60 - s * (x + w / 2), 50 - s * (y + h / 2));
            assertEquals(x, b.x);
            assertEquals(y, b.y);
          }
    assertTrue(new DepictorTransformation(v, null, 0, 0).isVoidTransformation());
    affine(new DepictorTransformation(v, null, 10, TARGET), 2, 0, 0);
  }

  @Test
  void highResolution() {
    var b = new GenericRectangle(-5, -2, 10, 4);
    for (int value : new int[] {0, 128, 5248, 65535}) {
      int mode = cModeInflateToHighResAVBL | value;
      double s = (value == 0 ? 24 : value / 256.0) / 10;
      affine(
          new DepictorTransformation(b, new GenericRectangle(-500, -500, 1000, 1000), 10, mode),
          s,
          0,
          0);
      affine(new DepictorTransformation(b, null, 10, mode), PIN ? 1 : s, 0, 0);
      var m = pair(0, 0, 10);
      var d = new GenericDepictor(m);
      var t = d.simpleUpdateCoords(null, mode);
      assertEquals(PIN, t == null);
      assertEquals(PIN ? 10 : s * 10, m.getBondLength(0), EPS);
    }
  }

  @Test
  void constructors() {
    var none = new ExtendedDepictor((StereoMolecule) null, null);
    assertEquals(0, none.getMoleculeCount());
    assertNull(none.getReaction());
    assertFalse(none.isFragment());
    assertNull(none.validateView(new Context(), null, 0));
    assertNull(none.updateCoords(new Context(), null, 0));
    var empty = new ExtendedDepictor((Reaction) null, null, true);
    assertFalse(empty.isFragment());
    assertEquals(0, empty.getMoleculeCount());
    var core = pair(0, 0, 10);
    core.setAtomicNo(1, Molecule.getAtomicNoFromLabel("R1", Molecule.cPseudoAtomsRGroups));
    assertEquals("R1", core.getAtomLabel(1));
    var part = pair(30, 0, 10);
    part.setAtomicNo(0, 0);
    part.setFragment(true);
    var array = new StereoMolecule[] {core, part};
    var plain = new ExtendedDepictor(array, null);
    var markush = new ExtendedDepictor(array, 1, null);
    assertTrue(markush.isFragment());
    assertEquals(2, markush.getMoleculeCount());
    assertSame(core, markush.getMolecule(0));
    assertSame(part, markush.getMoleculeDepictor(1).getMolecule());
    var c = new Context();
    plain.paintFragmentNumbers(c);
    assertTrue(c.labels.isEmpty());
    plain.setFragmentNoColor(-1);
    plain.paintFragmentNumbers(c);
    markush.setFragmentNoColor(-1);
    markush.paintFragmentNumbers(c);
    assertEquals(List.of("1", "2", "A", "R1"), c.labels);
    assertArrayEquals(new double[] {5, 0}, c.centers.get(0));
    assertArrayEquals(new double[] {35, 0}, c.centers.get(3));
  }

  @Test
  @SuppressWarnings("deprecation")
  void paint() {
    var c = new Context();
    var m = pair(10, 10, 20);
    var d = new ExtendedDepictor(m, null);
    var child = d.getMoleculeDepictor(0);
    d.setForegroundColor(Color.BLACK, Color.YELLOW);
    assertEquals(Color.YELLOW.getRGB(), child.getBackgroundRGB());
    d.setOverruleColor(Color.BLUE, Color.GREEN);
    assertEquals(Color.GREEN.getRGB(), child.getBackgroundRGB());
    d.setForegroundColor(Color.BLACK.getRGB(), Color.PINK.getRGB());
    d.setOverruleColor(0, 0);
    assertEquals(Color.PINK.getRGB(), child.getBackgroundRGB());
    d.setFactorTextSize(1.25);
    d.setDisplayMode(cDModeSuppressChiralText);
    d.setFragmentNoColor(0xff654321);
    assertNull(d.validateView(c, null, 0));
    c.setRGB(0xff123456);
    c.setFont(17, false, false);
    d.paint(c);
    assertEquals(17, c.size);
    assertEquals(0xff123456, c.rgb);
    assertEquals(List.of("1"), c.labels);
    assertFalse(c.lines.isEmpty());
    assertArrayEquals(new double[] {10, 10, 30, 10}, c.lines.get(0), EPS);
  }

  @Test
  @SuppressWarnings("deprecation")
  void defaultColors() {
    var d = new ExtendedDepictor(pair(1, 2, 20), null);
    var child = d.getMoleculeDepictor(0);
    for (Color fg : new Color[] {null, Color.BLACK})
      for (Color bg : new Color[] {null, Color.YELLOW}) {
        child.setForegroundColor(fg, bg);
        int expected = bg == null ? 0xffffffff : bg.getRGB();
        assertEquals(expected, child.getBackgroundRGB());
        d.setForegroundColor(0, Color.RED.getRGB());
        if (PIN && (fg == null || bg == null))
          assertThrows(NullPointerException.class, () -> d.setForegroundColor(fg, bg));
        else {
          d.setForegroundColor(fg, bg);
          assertEquals(expected, child.getBackgroundRGB());
        }
      }
  }

  @Test
  void repeatedScale() {
    var c = new Context();
    for (double[] lengths : new double[][] {{1.5}, {5, 10, 15}, {4, 8, 12, 100}}) {
      var mols = new StereoMolecule[lengths.length];
      for (int i = 0; i < mols.length; i++) mols[i] = pair(0, i * 30, lengths[i]);
      var d = new ExtendedDepictor(mols, null);
      double median = lengths.length == 1 ? 1.5 : 10;
      var view = new GenericRectangle(0, 0, 4000, 4000);
      for (int i = 0; i < 4; i++) {
        d.validateView(c, view, TARGET);
        for (int j = 0; j < mols.length; j++) {
          var dp = d.getMoleculeDepictor(j);
          double s = PIN && i % 2 == 1 ? 1 : 20 / median;
          assertEquals(lengths[j] * s, dp.getAtomX(1) - dp.getAtomX(0), EPS);
          assertEquals(lengths[j], mols[j].getBondLength(0));
        }
      }
    }
    var single = new StereoMolecule();
    single.addAtom(6);
    var d = new ExtendedDepictor(single, null);
    d.setDefaultAVBL(10);
    d.validateView(c, null, TARGET);
    d.validateView(c, null, TARGET);
    assertEquals(PIN ? 4 : 2, d.getMoleculeDepictor(0).getTransformation().getScaling(), EPS);
  }

  @Test
  void centers() {
    var c = new Context();
    for (double shift : new double[] {0, -2}) {
      var m = pair(.25 + shift, .75, 1.5);
      var d = new ExtendedDepictor(m, null);
      d.setFragmentNoColor(-1);
      d.validateView(c, new GenericRectangle(0, 0, 600, 400), TARGET);
      d.paintFragmentNumbers(c);
      var child = d.getMoleculeDepictor(0);
      assertEquals(300, (child.getAtomX(0) + child.getAtomX(1)) / 2, EPS);
      assertEquals(200, child.getAtomY(0), EPS);
      assertArrayEquals(
          PIN ? new double[] {shift == 0 ? 286 : 313, 190} : new double[] {300, 200},
          c.centers.remove(0),
          EPS);
    }
  }

  private static Reaction reaction() {
    var r = new Reaction();
    r.addReactant(pair(0, 0, 10));
    r.addProduct(pair(0, 0, 10));
    r.addCatalyst(pair(0, 0, 5));
    return r;
  }

  @Test
  void layout() {
    var r = reaction();
    var objects = new DrawingObjectList();
    var arrow = new ReactionArrow();
    objects.add(arrow);
    var d = new ExtendedDepictor(r, objects, true);
    assertSame(r, d.getReaction());
    assertFalse(d.isFragment());
    var c = new Context();
    assertNull(d.validateView(c, null, 0));
    assertNull(d.validateView(c, null, 0));
    assertEquals(1, objects.size());
    assertSame(arrow, objects.get(0));
    d.setFragmentNoColor(-1);
    d.paintFragmentNumbers(c);
    assertEquals(List.of("A", "P1"), c.labels);
    for (int i = 0; i < 2; i++) {
      var child = d.getMoleculeDepictor(i);
      assertEquals(24, child.getAtomX(1) - child.getAtomX(0), EPS);
      assertEquals(i == 1, arrow.isOnProductSide(child.getAtomX(0), child.getAtomY(0)));
      assertEquals(10, r.getMolecule(i).getBondLength(0));
    }
    assertEquals(5, r.getCatalyst(0).getBondLength(0));
    d.paintDrawingObjects(c);
    assertEquals(1, c.lines.size());
    assertEquals(48, c.lines.get(0)[2] - c.lines.get(0)[0], EPS);
    c.lines.clear();
    d.paintStructures(c);
    assertEquals(3, c.lines.size());
    var cat = c.lines.get(2);
    assertEquals(16, cat[2] - cat[0], EPS);
    assertTrue(cat[1] < c.lines.get(0)[1]);
  }

  @Test
  void commitLayout() {
    var c = new Context();
    for (boolean auto : new boolean[] {false, true})
      for (boolean shift : new boolean[] {false, true}) {
        var r = reaction();
        var list = new DrawingObjectList();
        var d = new ExtendedDepictor(r, list, auto);
        var view = shift ? new GenericRectangle(300, 200, 600, 400) : null;
        d.validateView(c, view, 0);
        c.lines.clear();
        d.paintStructures(c);
        var projected = List.copyOf(c.lines);
        var transform = d.updateCoords(c, view, 0);
        assertEquals(shift, transform != null);
        for (int i = 0; i < 3; i++) {
          var m = i == 2 ? r.getCatalyst(0) : r.getMolecule(i);
          var target = projected.get(i);
          if (PIN) {
            double dx = i == 2 || !shift ? 0 : transform.getOffsetX();
            double dy = i == 2 || !shift ? 0 : transform.getOffsetY();
            target = new double[] {dx, dy, dx + (i == 2 ? 5 : 10), dy};
          }
          assertArrayEquals(
              target,
              new double[] {m.getAtomX(0), m.getAtomY(0), m.getAtomX(1), m.getAtomY(1)},
              EPS);
        }
        if (!PIN) {
          assertNull(d.updateCoords(c, null, 0));
          c.lines.clear();
          d.paintStructures(c);
          for (int j = 0; j < 3; j++) assertArrayEquals(projected.get(j), c.lines.get(j), EPS);
        }
      }
    var shared = pair(0, 0, 10);
    var r = new Reaction();
    r.addReactant(shared);
    r.addProduct(shared);
    var d = new ExtendedDepictor(r, null, true);
    var view = new GenericRectangle(300, 200, 600, 400);
    d.validateView(c, view, 0);
    double x0 = d.getMoleculeDepictor(0).getAtomX(0), x1 = d.getMoleculeDepictor(1).getAtomX(0);
    assertTrue(x1 > x0);
    var t = d.updateCoords(c, view, 0);
    assertEquals(PIN ? 2 * t.getOffsetX() : x0, shared.getAtomX(0), EPS);
    assertEquals(PIN ? shared.getAtomX(0) : x1, d.getMoleculeDepictor(1).getAtomX(0), EPS);
  }

  @Test
  void commonTransform() {
    var c = new Context();
    var m = pair(0, 0, 10);
    var list = new DrawingObjectList();
    var arrow = new ReactionArrow();
    arrow.setCoordinates(0, 30, 40, 30);
    list.add(arrow);
    var d = new ExtendedDepictor(m, list);
    var t = d.validateView(c, new GenericRectangle(100, 200, 500, 500), 0);
    assertNotNull(t);
    assertEquals(0, m.getAtomX(0));
    var result = d.updateCoords(c, null, 0);
    affine(result, 1, t.getOffsetX(), t.getOffsetY());
    assertEquals(t.getOffsetX(), m.getAtomX(0), EPS);
    assertEquals(10, m.getBondLength(0), EPS);
    assertTrue(d.getMoleculeDepictor(0).getTransformation().isVoidTransformation());
    d.paintDrawingObjects(c);
    assertArrayEquals(
        new double[] {t.transformX(0), t.transformY(30), t.transformX(40), t.transformY(30)},
        c.lines.get(0),
        EPS);
    assertNull(d.updateCoords(c, null, 0));
  }
}
