import static com.actelion.research.chem.reaction.ReactionClassifier.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class ReactionClassifierTest {
  private static final boolean PIN = true;
  @TempDir static Path folder;
  private static final Map<String, String> outcomes = new TreeMap<>();

  private static Path location(Class<?> c) throws Exception {
    return Path.of(c.getProtectionDomain().getCodeSource().getLocation().toURI());
  }

  // The pinned classifier opens errout.txt in its working directory.
  // Only exercise that path in a new JVM in a test-owned directory.
  private static synchronized String observed(String key) throws Exception {
    if (outcomes.isEmpty()) observe(false);
    return outcomes.get(key);
  }

  private static synchronized void observe(boolean inChild) throws Exception {
    if (inChild) {
      collect();
      return;
    }
    if (!outcomes.isEmpty()) return;
    String cp = location(ReactionClassifierTest.class) + File.pathSeparator + location(Reaction.class);
    Path result = folder.resolve("out");
    var command = new ArrayList<String>();
    command.add(Path.of(System.getProperty("java.home"), "bin", "java").toString());
    // Append this process's measurements to the same JaCoCo execution file.
    for (String arg : java.lang.management.ManagementFactory.getRuntimeMXBean().getInputArguments())
      if (arg.startsWith("-javaagent:") && arg.contains("org.jacoco.agent-") && arg.contains("=destfile="))
        command.add(arg);
    Collections.addAll(command, "-ea", "-cp", cp, ReactionClassifierTest.class.getName(), folder.toString());
    var child = new ProcessBuilder(command)
        .directory(folder.toFile()).redirectOutput(result.toFile()).redirectErrorStream(true).start();
    try {
      assertTrue(child.waitFor(30, TimeUnit.SECONDS));
      assertEquals(0, child.exitValue(), () -> result.toFile().length() + " output bytes");
    } finally {
      if (child.isAlive()) child.destroyForcibly();
    }
    for (String s : Files.readAllLines(result)) {
      int split = s.indexOf('=');
      if (split > 0) outcomes.put(s.substring(0, split), s.substring(split + 1));
    }
  }

  private static Reaction reaction(String a, String b) {
    var p = new SmilesParser();
    p.setRandomSeed(19);
    var r = new Reaction();
    r.addReactant(p.parseMolecule(a));
    r.addProduct(p.parseMolecule(b));
    return r;
  }

  private static Reaction substitution(int label) {
    Reaction r = reaction("CBr", "CO");
    for (int i = 0; i < 2; i++) r.getMolecule(i).setAtomMapNo(0, label, false);
    return r;
  }

  private static String evaluate(ReactionClassifier c, Reaction r) {
    try {
      int result = c.classify(r);
      var z = c.getClassificationResult();
      return result + "/" + (z == null ? "-" : z.mUnitRxns + "/" + z.mUnitName[0]);
    } catch (ArrayIndexOutOfBoundsException | NullPointerException e) {
      return e.getClass().getSimpleName();
    }
  }

  public static void main(String[] args) throws Exception {
    if (args.length != 1 || !Files.isSameFile(Path.of("."), Path.of(args[0])))
      throw new IllegalArgumentException("Missing test directory");
    observe(true);
  }

  private static void collect() throws Exception {
    Path debug = Path.of("errout.txt");
    if (Files.exists(debug)) throw new IllegalStateException();
    Files.writeString(debug, "keep", StandardOpenOption.CREATE_NEW);
    var c = new ReactionClassifier();
    System.out.println("simple=" + evaluate(c, substitution(1)));
    System.out.println("preserved=" + Files.readString(debug).equals("keep"));
    System.out.println("invalid=" + c.classify(cIndexFullPermutation, substitution(1)));
    System.out.println("cleared=" + (c.getClassificationResult() == null));
    System.out.println("alcohol=" + evaluate(c, reaction("[CH3:1][OH:2]", "[CH2:1]=[O:2]")));
    System.out.println("badMap=" + evaluate(c, reaction("[CH3:1][CH2:1][CH3:1]", "C")));
    System.out.println("changed=" + evaluate(c, reaction("[CH2:1]=[CH2:2]", "[CH3:1][CH3:2]")));
    System.out.println("same=" + evaluate(c, reaction("C", "C")));
    for (int label : new int[] {1, 127, 255, 256, 511, 512, 513, 999, 32767, 32768, Integer.MAX_VALUE}) {
      Reaction r = substitution(label);
      System.out.println("label" + label + "=" + evaluate(new ReactionClassifier(), r));
      System.out.println("kept" + label + "=" + (r.getReactant(0).getAtomMapNo(0) == label
          && r.getProduct(0).getAtomMapNo(0) == label));
    }
    for (int n : new int[] {1, 63, 64, 65, 66}) {
      String s = "C".repeat(n);
      System.out.println("left" + n + "=" + evaluate(c, reaction(s, "C")));
      System.out.println("right" + n + "=" + evaluate(c, reaction("C", s)));
    }
    Files.delete(debug);
    Files.createDirectory(debug);
    System.out.println("directory=" + evaluate(new ReactionClassifier(), substitution(1)));
  }

  @Test
  void diagnostics() throws Exception {
    assertEquals(Boolean.toString(!PIN), observed("preserved"));
    assertEquals(PIN ? "NullPointerException" : "0/1/S", observed("directory"));
  }

  @Test
  void changes() throws Exception {
    assertEquals("0/1/S", observed("simple"));
    assertEquals("0/1/X", observed("alcohol"));
    assertEquals("0/1/RA", observed("changed"));
    assertEquals(cErrorNoChangingAtoms + "/-", observed("same"));
  }

  @Test
  void previousResult() throws Exception {
    assertEquals(String.valueOf(cErrorNoDatabaseReaction), observed("invalid"));
    assertEquals(Boolean.toString(!PIN), observed("cleared"));
    assertEquals(cErrorEductMapNoOverused + (PIN ? "/1/X" : "/-"), observed("badMap"));
  }

  @Test
  void freshFailure() throws Exception {
    var classifier = new ReactionClassifier();
    assertNull(classifier.getClassificationResult());
    assertEquals(cErrorNoDatabaseReaction, classifier.classify(cIndexOnePermToFile, substitution(1)));
    assertNull(classifier.getClassificationResult());
  }

  @Test
  void fragmentCapacity() throws Exception {
    for (String side : List.of("left", "right"))
      for (int n : new int[] {64, 65, 66})
        assertEquals(PIN ? "ArrayIndexOutOfBoundsException"
            : (n == 64 ? cErrorNoChangingAtoms : cErrorFragmentAtomLimit) + "/-", observed(side + n));
  }

  @Test
  void smallerChains() throws Exception {
    for (String side : List.of("left", "right"))
      for (int n : new int[] {1, 63})
        assertEquals(cErrorNoChangingAtoms + "/-", observed(side + n));
  }

  @Test
  void largeLabels() throws Exception {
    for (int n : new int[] {512, 513, 999, 32767, 32768, Integer.MAX_VALUE}) {
      assertEquals(PIN ? "ArrayIndexOutOfBoundsException" : n > 32767 ? "29/-" : "0/1/S", observed("label" + n));
      assertEquals("true", observed("kept" + n));
    }
  }

  @Test
  void ordinaryLabels() throws Exception {
    for (int n : new int[] {1, 127, 255, 256, 511}) {
      assertEquals("0/1/S", observed("label" + n));
      assertEquals("true", observed("kept" + n));
    }
  }
}
