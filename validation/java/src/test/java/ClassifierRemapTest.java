import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionClassifier;
import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ClassifierRemapTest {
  private static final boolean PIN = true;

  private static Path location(Class<?> type) throws Exception {
    return Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI());
  }

  @TempDir Path directory;

  // Classification can truncate errout.txt. Only the child in this test's directory may call it.
  private static List<String> observe(Path directory, int label, boolean split) throws Exception {
    if (directory == null) {
      collect(label, split);
      return List.of();
    }
    String cp = location(ClassifierRemapTest.class) + File.pathSeparator + location(Reaction.class);
    Path output = directory.resolve("output");
    Process child =
        ChildJvm.launch(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-ea",
                "-cp",
                cp,
                ClassifierRemapTest.class.getName(),
                directory.toString(),
                Integer.toString(label),
                Boolean.toString(split))
            .directory(directory.toFile())
            .redirectOutput(output.toFile())
            .redirectErrorStream(true)
            .start();
    try {
      assertTrue(child.waitFor(30, TimeUnit.SECONDS));
      assertEquals(0, child.exitValue());
      return Files.readAllLines(output);
    } finally {
      if (child.isAlive()) child.destroyForcibly();
    }
  }

  public static void main(String[] args) throws Exception {
    if (args.length != 3
        || !Files.isSameFile(Path.of("."), Path.of(args[0]))
        || Files.exists(Path.of("errout.txt")))
      throw new IllegalArgumentException("Run in the test directory");
    observe(null, Integer.parseInt(args[1]), Boolean.parseBoolean(args[2]));
  }

  private static void collect(int label, boolean split) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(19);
    Reaction r = new Reaction();
    r.addReactant(p.parseMolecule("[CH3:4]CBr"));
    r.addReactant(p.parseMolecule("[NH3:2]"));
    r.getReactant(0).setAtomMapNo(1, label, false);
    if (split) {
      r.addProduct(p.parseMolecule("C[NH:2]C"));
      r.addProduct(p.parseMolecule("[CH4:4]"));
      r.getProduct(0).setAtomMapNo(0, label, false);
      r.getProduct(0).setAtomMapNo(2, label, false);
    } else {
      r.addProduct(p.parseMolecule("[CH3:4]C[NH:2]C[CH3:4]"));
      r.getProduct(0).setAtomMapNo(1, label, false);
      r.getProduct(0).setAtomMapNo(3, label, false);
    }
    ReactionClassifier c = new ReactionClassifier();
    for (int attempt = 0; attempt < 2; attempt++) {
      try {
        int code = c.classify(r);
        System.out.println(
            code + "/" + r.getReactants() + "/" + r.getHighestMapNo() + "/" + r.isMapped());
      } catch (ArrayIndexOutOfBoundsException e) {
        System.out.println("bounds");
      }
    }
  }

  @Test
  void incompleteFragment() throws Exception {
    assertEquals(
        PIN ? List.of("9/3/5/false", "9/4/5/false") : List.of("9/2/5/false", "9/2/5/false"),
        observe(directory, 5, true));
  }

  @Test
  void ordinaryDuplicate() throws Exception {
    assertEquals(List.of("0/3/7/true", "0/3/7/true"), observe(directory, 5, false));
  }

  @Test
  void oldCapacity() throws Exception {
    assertEquals(
        PIN ? List.of("9/3/511/false", "9/4/511/false") : List.of("0/3/513/true", "0/3/513/true"),
        observe(directory, 511, false));
  }

  @Test
  void exhaustedCapacity() throws Exception {
    assertEquals(
        PIN ? List.of("bounds", "bounds") : List.of("9/2/32766/false", "9/2/32766/false"),
        observe(directory, 32766, false));
  }
}
