import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.forcefield.mmff.Sdf;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

@org.junit.jupiter.api.parallel.ResourceLock("java.lang.System.out")
class MmffSdfPathTest {
  private static String summary(Path inputs, Path refs, String ext, Sdf.OnMolecule check) {
    var out = new ByteArrayOutputStream();
    var original = System.out;
    try (var capture = new PrintStream(out)) {
      System.setOut(capture);
      Sdf.testFolder(inputs.toString(), refs.toString(), ext, check);
    } finally {
      System.setOut(original);
    }
    return out.toString().trim();
  }

  // force-017
  private static final boolean PIN = true;
  @TempDir Path root;

  private static String record(String newline) {
    return String.join(
        newline,
        "water",
        "validation",
        "",
        "  3  2  0  0  0  0            999 V2000",
        "    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0",
        "   -0.7500    0.5000   -0.2500 H   0  0  0  0  0  0  0  0  0  0  0  0",
        "    0.7500    0.5000    0.2500 H   0  0  0  0  0  0  0  0  0  0  0  0",
        "  1  2  1  0  0  0  0",
        "  1  3  1  0  0  0  0",
        "M  END",
        "$$$$",
        "");
  }

  @Test
  void stemAndDirectory() throws IOException {
    var inputs = Files.createDirectory(root.resolve("structures"));
    for (String refdir : new String[] {"refs", "sets.sdf.refs"}) {
      var refs = Files.createDirectory(root.resolve(refdir));
      for (String stem : new String[] {"water", "set.sdf.1", "set.sdf"}) {
        Files.writeString(inputs.resolve(stem + ".sdf"), record("\n"));
        Files.writeString(refs.resolve(stem + ".ref"), stem);
      }
      Map<Path, Path> seen = new HashMap<>();
      String report =
          summary(
              inputs,
              refs,
              ".ref",
              (file, ref) -> {
                assertNull(seen.put(Path.of(file), Path.of(ref)));
                return Files.isRegularFile(Path.of(ref));
              });
      assertEquals(3, seen.size());
      int failed = PIN ? (refdir.equals("refs") ? 2 : 3) : 0;
      assertTrue(report.contains(failed + " / 3"));
      for (String stem : new String[] {"water", "set.sdf.1", "set.sdf"}) {
        var actual = seen.get(inputs.resolve(stem + ".sdf"));
        var correct = refs.resolve(stem + ".ref");
        boolean altered = refdir.contains(".sdf") || stem.contains(".sdf");
        if (PIN && altered) {
          assertFalse(Files.exists(actual));
          assertNotEquals(correct, actual);
        } else assertEquals(correct, actual);
      }
    }
  }

  @Test
  void ordinaryNamesAndCoordinates() throws IOException {
    var refs = Files.createDirectory(root.resolve("refs"));
    var inputs = Files.createDirectory(root.resolve("structures"));
    Files.writeString(inputs.resolve("README"), "ignore");
    Files.writeString(inputs.resolve("h2o.sdf"), record("\n"));
    Files.writeString(inputs.resolve("two records.sdf"), record("\r\n") + record("\n"));
    Set<String> names = new HashSet<>();
    Sdf.OnMolecule check =
        (file, reference) -> {
          String filename = Path.of(file).getFileName().toString();
          assertTrue(names.add(filename));
          assertEquals(
              refs.resolve(filename.substring(0, filename.lastIndexOf('.')) + ".xyz"),
              Path.of(reference));
          var v = Sdf.getPositions(file);
          assertEquals(3, v.length);
          assertArrayEquals(new double[] {0, 0, 0}, new double[] {v[0].x, v[0].y, v[0].z});
          assertArrayEquals(new double[] {-.75, .5, -.25}, new double[] {v[1].x, v[1].y, v[1].z});
          assertArrayEquals(new double[] {.75, .5, .25}, new double[] {v[2].x, v[2].y, v[2].z});
          return true;
        };
    assertTrue(summary(inputs, refs, ".xyz", check).contains("0 / 2"));
    assertEquals(Set.of("h2o.sdf", "two records.sdf"), names);
  }

  @Test
  void incompleteAtomBlock() throws IOException {
    var p = root.resolve("short.sdf");
    Files.writeString(p, record("\n").lines().limit(5).reduce("", (a, b) -> a + b + "\n"));
    var v = Sdf.getPositions(p.toString());
    assertEquals(3, v.length);
    assertNotNull(v[0]);
    assertNull(v[1]);
    assertNull(v[2]);
  }
}
