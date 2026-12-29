import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.chem.mmp.MMP;
import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MmpNumericTest {
  private static final boolean PIN = true;
  @TempDir Path temp;

  private static String export(int n, String category) throws Exception {
    var sdf = new StringBuilder();
    var mol = new SmilesParser().parseMolecule("CCCCO");
    for (int i = n; i >= 1; i--) {
      mol.setName("row" + i);
      sdf.append(new MolfileCreator(mol).getMolfile());
      sdf.append(">  <A>\n").append(i).append("\n\n");
      sdf.append(">  <Class>\n").append(category).append("\n\n");
      sdf.append(">  <IC50_uM>\n")
          .append(
              switch (i) {
                case 1 -> "1";
                case 2 -> ">=10";
                case 3 -> "<0.1";
                case 4 -> "<=10";
                case 5 -> ">100";
                default -> "N/A";
              })
          .append("\n\n$$$$\n");
    }
    var parser =
        new SDFileParser(new StringReader(sdf.toString()), new String[] {"A", "Class", "IC50_uM"});
    var text = new StringWriter();
    new MMP("records", parser, false).writeMMPFile(new PrintWriter(text));
    return text.toString();
  }

  private static String bounds(String data) {
    return data.lines()
        .filter(s -> s.startsWith("<columnName=\"A\" "))
        .findFirst()
        .orElseThrow()
        .split(" longName=")[0];
  }

  private static String expected(String low, String high) {
    return "<columnName=\"A\" percentile5=\"" + low + "\" percentile95=\"" + high + "\"";
  }

  @Test
  void numericControls() throws Exception {
    for (int n : new int[] {1, 5, 19, 21, 39, 41}) {
      String output = export(n, "control");
      assertEquals(expected((n / 20 + 1) + ".0", (19 * n / 20 + 1) + ".0"), bounds(output));
      assertTrue(
          output.contains("moleculeIndex\tidcoordinates2D\tmolecule\tmoleculeName\tA\tpIC50"));
      assertFalse(output.contains("<columnName=\"Class\""));
      String[] transformed = {"6.0", "<=5.0", ">7.0", ">=5.0", "<4.0"};
      for (int i = 1; i <= Math.min(n, 5); i++)
        assertTrue(output.contains("\trow" + i + "\t" + i + "\t" + transformed[i - 1]));
    }
  }

  public static class Cases {
    public static void main(String[] args) throws Exception {
      for (int n : new int[] {2, 20, 40, 60}) {
        try {
          String output = export(n, n == 2 ? "A" : "control");
          if (output.contains("<columnName=\"Class\"")) throw new AssertionError();
          System.out.println(bounds(output));
        } catch (IndexOutOfBoundsException e) {
          System.out.println(e.getClass().getSimpleName());
        }
      }
    }
  }

  @Test
  void columnBounds() throws Exception {
    assertEquals(expected("1.0", "2.0"), bounds(export(2, "control")));
    // A failed MMP constructor leaves its temporary files open. Isolate both expected pin failures.
    var cp = new LinkedHashSet<String>();
    for (Class<?> c : List.of(MmpNumericTest.class, MMP.class, SDFileParser.class))
      cp.add(Path.of(c.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Process p =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Xmx192m",
                "-Djava.io.tmpdir=" + temp,
                "-cp",
                String.join(File.pathSeparator, cp),
                Cases.class.getName())
            .start();
    try {
      assertTrue(p.waitFor(30, TimeUnit.SECONDS));
      assertEquals(0, p.exitValue(), () -> p.errorReader().lines().toList().toString());
      assertEquals(
          PIN
              ? List.of(
                  "StringIndexOutOfBoundsException",
                  "IndexOutOfBoundsException",
                  expected("3.5", "39.5"),
                  expected("4.5", "58.5"))
              : List.of(
                  expected("1.0", "2.0"),
                  expected("1.5", "19.5"),
                  expected("2.5", "38.5"),
                  expected("3.5", "57.5")),
          p.inputReader().lines().toList());
    } finally {
      p.destroyForcibly();
    }
  }
}
