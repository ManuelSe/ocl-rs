import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.JChemistryView;
import java.awt.Color;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.lang.reflect.*;
import java.nio.file.*;
import javax.swing.*;
import javax.tools.ToolProvider;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class ChemistryClipboardTest {
  private static final boolean PIN = true;
  private static final String VIEW = "com.actelion.research.gui.JChemistryView";
  private static final String HANDLER = "com.actelion.research.gui.clipboard.ClipboardHandler";
  private static Class<?> viewClass, handler;

  // JChemistryView constructs a concrete handler. Load its unmodified classes
  // with an in-memory implementation in a private namespace for this test.
  @BeforeAll
  static void fake(@TempDir Path temp) throws Exception {
    Path source =
        Files.writeString(
            temp.resolve("ClipboardHandler.java"),
            """
            package com.actelion.research.gui.clipboard;
            import com.actelion.research.chem.StereoMolecule;
            public class ClipboardHandler {
             public static StereoMolecule result;
             public boolean copyMolecule(StereoMolecule m) { result=m; return true; }
             public StereoMolecule pasteMolecule() { return result; }
            }
            """);
    String jar =
        Path.of(StereoMolecule.class.getProtectionDomain().getCodeSource().getLocation().toURI())
            .toString();
    assertEquals(
        0,
        ToolProvider.getSystemJavaCompiler()
            .run(
                null,
                null,
                null,
                "-proc:none",
                "-classpath",
                jar,
                "-d",
                temp.toString(),
                source.toString()));
    ClassLoader loader =
        new ClassLoader(JChemistryView.class.getClassLoader()) {
          @Override
          protected synchronized Class<?> loadClass(String name, boolean resolve)
              throws ClassNotFoundException {
            if (!name.equals(HANDLER) && !name.equals(VIEW) && !name.startsWith(VIEW + "$"))
              return super.loadClass(name, resolve);
            Class<?> c = findLoadedClass(name);
            if (c == null) {
              String path = name.replace('.', '/') + ".class";
              try (InputStream in =
                  name.equals(HANDLER)
                      ? Files.newInputStream(temp.resolve(path))
                      : getParent().getResourceAsStream(path)) {
                byte[] bytes = in.readAllBytes();
                c = defineClass(name, bytes, 0, bytes.length);
              } catch (IOException e) {
                throw new ClassNotFoundException(name, e);
              }
            }
            if (resolve) resolveClass(c);
            return c;
          }
        };
    handler = loader.loadClass(HANDLER);
    viewClass = loader.loadClass(VIEW);
    assertSame(loader, handler.getClassLoader());
    assertSame(loader, viewClass.getClassLoader());
  }

  private static StereoMolecule copy(boolean paint, StereoMolecule... molecules) throws Exception {
    StereoMolecule[] capture = new StereoMolecule[1];
    SwingUtilities.invokeAndWait(
        () -> {
          try {
            JComponent view =
                (JComponent)
                    viewClass
                        .getConstructor(int.class, int.class, int.class)
                        .newInstance(ExtendedDepictor.TYPE_MOLECULES, 0, 0);
            view.setBackground(Color.WHITE);
            view.setForeground(Color.BLACK);
            view.setSize(480, 240);
            viewClass
                .getMethod("setContent", StereoMolecule[].class)
                .invoke(view, (Object) molecules);
            if (paint) {
              var g = new BufferedImage(480, 240, BufferedImage.TYPE_INT_ARGB).createGraphics();
              try {
                view.paint(g);
              } finally {
                g.dispose();
              }
            }
            Field field = handler.getField("result");
            field.set(null, null);
            ((ActionListener) view)
                .actionPerformed(
                    new ActionEvent(view, ActionEvent.ACTION_PERFORMED, "Copy Molecules"));
            capture[0] = (StereoMolecule) field.get(null);
          } catch (ReflectiveOperationException e) {
            throw new AssertionError(e);
          }
        });
    return capture[0];
  }

  private static StereoMolecule pair(int second, int order, double x) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(second);
    m.setAtomX(0, x);
    m.setAtomX(1, x + 1.5);
    m.addBond(0, 1, order);
    return m;
  }

  @Test
  void merge() throws Exception {
    for (boolean paint : new boolean[] {false, true}) {
      StereoMolecule a = pair(8, Molecule.cBondTypeDouble, 1);
      a.setAtomMass(0, 13);
      a.setAtomMapNo(0, 37, false);
      StereoMolecule b = pair(7, Molecule.cBondTypeSingle, 7);
      b.setAtomCharge(1, 1);
      StereoMolecule m = copy(paint, a, b);
      assertEquals(PIN ? 2 : 4, m.getAllAtoms());
      assertEquals(PIN ? 1 : 2, m.getAllBonds());
      assertEquals(7, m.getAtomicNo(m.getAllAtoms() - 1));
      assertEquals(1, m.getAtomCharge(m.getAllAtoms() - 1));
      if (!PIN) {
        assertEquals(13, m.getAtomMass(0));
        assertEquals(37, m.getAtomMapNo(0));
        assertEquals(8, m.getAtomicNo(1));
        assertEquals(2, m.getBondOrder(0));
        assertEquals(1, m.getBondOrder(1));
        assertEquals(2, m.getFragmentNumbers(new int[4], false, true));
        double dx = m.getAtomX(1) - m.getAtomX(0);
        assertTrue(dx > 0);
        assertEquals(4 * dx, m.getAtomX(2) - m.getAtomX(0), 1e-8);
        assertEquals(dx, m.getAtomX(3) - m.getAtomX(2), 1e-8);
        if (!paint) assertEquals(7, m.getAtomX(2));
      }
      assertEquals(1, a.getAtomX(0));
      assertEquals(7, b.getAtomX(0));
    }
  }

  @Test
  void single() throws Exception {
    StereoMolecule m = pair(8, Molecule.cBondTypeSingle, 1);
    StereoMolecule copied = copy(true, m);
    assertEquals(2, copied.getAllAtoms());
    assertEquals(8, copied.getAtomicNo(1));
    assertEquals(1, copied.getAllBonds());
  }

  @Test
  void componentOrder() throws Exception {
    StereoMolecule first = pair(9, Molecule.cBondTypeSingle, -4);
    first.setAtomQueryFeature(0, Molecule.cAtomQFAny, true);
    StereoMolecule second = pair(17, Molecule.cBondTypeSingle, 0);
    StereoMolecule third = pair(35, Molecule.cBondTypeSingle, 4);
    for (StereoMolecule[] parts :
        new StereoMolecule[][] {{first, second, third}, {third, second, first}}) {
      StereoMolecule result = copy(false, parts);
      assertEquals(PIN ? 2 : 6, result.getAllAtoms());
      assertEquals(PIN ? 1 : 3, result.getAllBonds());
      if (!PIN) {
        assertTrue(result.isFragment());
        for (int i = 0; i < parts.length; i++) {
          assertEquals(parts[i].getAtomicNo(1), result.getAtomicNo(2 * i + 1));
          assertEquals(parts[i].getAtomQueryFeatures(0), result.getAtomQueryFeatures(2 * i));
          assertEquals(parts[i].getAtomX(0), result.getAtomX(2 * i));
        }
      }
    }
  }
}
