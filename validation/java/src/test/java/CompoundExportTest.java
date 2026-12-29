import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.gui.*;
import java.awt.event.*;
import java.io.*;
import java.nio.file.*;
import java.util.List;
import javax.swing.*;
import javax.tools.ToolProvider;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class CompoundExportTest {
  private static final boolean PIN = true;
  private static final String VIEW = "com.actelion.research.gui.CompoundCollectionPane";
  private static final String CHOOSER = "com.actelion.research.gui.FileHelper";
  private static Class<?> viewClass, chooser;

  // CompoundCollectionPane constructs FileHelper. Load its unmodified classes
  // with a temporary file selector in a private namespace for this test.
  @BeforeAll
  static void fake(@TempDir Path temp) throws Exception {
    Path source =
        Files.writeString(
            temp.resolve("FileHelper.java"),
            """
            package com.actelion.research.gui;
            public class FileHelper {
             public static String path;
             public FileHelper(java.awt.Component parent) {}
             public String selectFileToSave(String title, int format, String name) {return path;}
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
        new ClassLoader(CompoundCollectionPane.class.getClassLoader()) {
          @Override
          protected synchronized Class<?> loadClass(String name, boolean resolve)
              throws ClassNotFoundException {
            if (!name.equals(CHOOSER) && !name.equals(VIEW) && !name.startsWith(VIEW + "$"))
              return super.loadClass(name, resolve);
            Class<?> c = findLoadedClass(name);
            if (c == null) {
              String path = name.replace('.', '/') + ".class";
              try (InputStream in =
                  name.equals(CHOOSER)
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
    chooser = loader.loadClass(CHOOSER);
    viewClass = loader.loadClass(VIEW);
    assertSame(loader, chooser.getClassLoader());
    assertSame(loader, viewClass.getClassLoader());
  }

  @TempDir Path dir;

  private Path save(CompoundCollectionModel<?> model, String command) throws Exception {
    var path = dir.resolve("export");
    SwingUtilities.invokeAndWait(
        () -> {
          try {
            chooser.getField("path").set(null, path.toString());
            var listener =
                (ActionListener)
                    viewClass
                        .getConstructor(
                            CompoundCollectionModel.class,
                            boolean.class,
                            int.class,
                            int.class,
                            int.class)
                        .newInstance(model, true, 0, 0, 0);
            listener.actionPerformed(
                new ActionEvent(listener, ActionEvent.ACTION_PERFORMED, command));
          } catch (ReflectiveOperationException e) {
            throw new AssertionError(e);
          }
        });
    return path;
  }

  @Test
  void compactDwar() throws Exception {
    dwar(new DefaultCompoundCollectionModel.IDCode(), PIN);
  }

  @Test
  void moleculeDwar() throws Exception {
    dwar(new DefaultCompoundCollectionModel.Molecule(), false);
  }

  private void dwar(CompoundCollectionModel<?> model, boolean joined) throws Exception {
    var first = new SmilesParser().parseMolecule("CCO");
    // An ordinary redraw of ethanol would not recover this right angle.
    for (int a = 0; a < 3; a++) {
      first.setAtomX(a, a == 0 ? 0 : 1);
      first.setAtomY(a, a == 2 ? 1 : 0);
    }
    var second = new SmilesParser().parseMolecule("[13CH3][C@H](F)[NH3+]");
    model.addMoleculeList(List.of(first, second));
    var path = save(model, "Save DataWarrior-File...");
    var lines = Files.readAllLines(path);
    assertTrue(lines.contains("<rowcount=\"2\">"));
    assertTrue(lines.contains("<columnProperty=\"specialType\tidcode\">"));
    assertTrue(lines.contains("<columnProperty=\"specialType\tidcoordinates2D\">"));
    assertTrue(lines.contains("<columnProperty=\"parent\tStructure\">"));
    assertEquals("Structure\tcoords", lines.get(lines.size() - 3));
    var parser = new DWARFileParser(path.toFile());
    try {
      assertEquals(2, parser.getRowCount());
      assertTrue(parser.hasStructures());
      assertTrue(parser.hasStructureCoordinates2D());
      for (int i = 0; i < 2; i++) {
        var m = i == 0 ? first : second;
        var c = new Canonizer(m);
        var id = c.getIDCode();
        String coords = c.getEncodedCoordinates();
        assertFalse(coords.isEmpty());
        if (model instanceof DefaultCompoundCollectionModel.IDCode)
          assertEquals(id + " " + coords, model.getCompound(i));
        assertTrue(parser.next());
        String expected = joined ? id + " " + coords : id;
        assertEquals(expected + "\t" + (joined ? "" : coords), lines.get(lines.size() - 2 + i));
        assertEquals(expected, parser.getIDCode());
        assertEquals(joined ? null : coords, parser.getCoordinates2D());
        if (!joined) {
          var result = parser.getMolecule();
          assertEquals(3 + i, result.getAllAtoms());
          assertEquals(id, result.getIDCode());
          double scale = result.getAverageBondLength();
          assertTrue(scale > 0);
          if (i == 0) {
            double[] lengths = new double[3];
            for (int a = 0; a < 3; a++)
              lengths[a] =
                  result.getAtomCoordinates(a).distance(result.getAtomCoordinates((a + 1) % 3))
                      / scale;
            java.util.Arrays.sort(lengths);
            assertArrayEquals(new double[] {1, 1, Math.sqrt(2)}, lengths, 1e-6);
          }
        }
      }
      assertFalse(parser.next());
    } finally {
      parser.close();
    }
  }

  @Test
  void sdfVersions() throws Exception {
    var model = new DefaultCompoundCollectionModel.IDCode();
    var m = new SmilesParser().parseMolecule("[13CH3][C@H](F)[NH3+]");
    model.addMolecule(0, m);
    for (int v : new int[] {2, 3}) {
      var path = save(model, "Save SD-File V" + v + "...");
      assertTrue(Files.readString(path).contains("V" + v + "000"));
      var parser = new SDFileParser(path.toFile());
      try {
        assertTrue(parser.next());
        assertEquals(m.getIDCode(), parser.getMolecule().getIDCode());
        assertFalse(parser.next());
      } finally {
        parser.close();
      }
    }
  }
}
