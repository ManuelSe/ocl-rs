import static com.actelion.research.chem.reaction.ReactionClassifier.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.*;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.function.Function;
import org.junit.jupiter.api.Test;

class ClassifierCarbonTest {
  static final int[] MODES = {cIndexNone, cIndexOnePermToFile, cIndexFullPermutation};

  private static String location(Class<?> type) throws Exception {
    return Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toString();
  }

  // Only a child in a fresh test directory may run the classifier's errout.txt writer.
  static List<String> observe(Class<?> owner, Function<List<String>, ProcessBuilder> launch)
      throws Exception {
    String cp = String.join(File.pathSeparator, location(owner), location(ClassifierCarbonTest.class),
        location(ReactionClassifier.class), location(Reaction.class));
    Path dir = Files.createTempDirectory("classifier").toAbsolutePath();
    Path output = dir.resolve("out");
    try {
      Process child = launch.apply(List.of(
          Path.of(System.getProperty("java.home"), "bin", "java").toString(),
          "-ea", "-cp", cp, owner.getName(), dir.toString()))
          .directory(dir.toFile()).redirectOutput(output.toFile()).redirectErrorStream(true).start();
      try {
        assertTrue(child.waitFor(30, TimeUnit.SECONDS));
        assertEquals(0, child.exitValue());
        return Files.readAllLines(output);
      } finally {
        if (child.isAlive()) child.destroyForcibly().waitFor();
      }
    } finally {
      Files.deleteIfExists(dir.resolve("errout.txt"));
      Files.deleteIfExists(output);
      Files.delete(dir);
    }
  }

  static void guard(String[] args) throws Exception {
    if (args.length != 1 || !Files.isSameFile(Path.of("."), Path.of(args[0]))
        || Files.exists(Path.of("errout.txt")))
      throw new IllegalArgumentException("Run in a fresh test directory");
  }

  static Classification classify(ReactionClassifier classifier, int mode, DatabaseReaction r) {
    int status = mode == cIndexNone ? classifier.classify(r) : classifier.classify(mode, r);
    if (status != cErrorNoError) throw new AssertionError(status);
    Classification c = classifier.getClassificationResult();
    if (c == null || c.mUnitRxns != 1) throw new AssertionError("Expected one reaction unit");
    return c;
  }

  static DatabaseReaction pair(boolean reverse, String product, String... reactants) {
    var p = new SmilesParser();
    p.setRandomSeed(19);
    var r = new DatabaseReaction();
    if (reverse) r.addReactant(p.parseMolecule(product));
    for (String s : reactants) {
      if (reverse) r.addProduct(p.parseMolecule(s));
      else r.addReactant(p.parseMolecule(s));
    }
    if (!reverse) r.addProduct(p.parseMolecule(product));
    return r;
  }

  // A 4- or 6-carbon conjugated chain. On closure all path bond orders alternate
  // in the opposite phase and a single C-C bond joins the two termini.
  private static StereoMolecule chain(int n, boolean ring, boolean methyl, boolean reverse,
      boolean rename) {
    var m = new StereoMolecule();
    int count = methyl ? n + 1 : n;
    int[] ix = new int[count];
    for (int row = 0; row < count; row++) {
      int pos = reverse ? count - row - 1 : row;
      ix[pos] = m.addAtom(6);
      m.setAtomMapNo(ix[pos], rename ? 87 - 11 * pos : pos + 1, false);
    }
    for (int i = 1; i < n; i++)
      m.addBond(ix[i - 1], ix[i], (i % 2 == 0) == ring ? 2 : 1);
    if (ring) m.addBond(ix[0], ix[n - 1], 1);
    if (methyl) m.addBond(ix[0], ix[n], 1);
    return m;
  }

  static DatabaseReaction electrocyclic(int mask) {
    int n = (mask & 1) == 0 ? 4 : 6;
    boolean opening = (mask & 2) != 0, methyl = (mask & 4) != 0, rename = (mask & 8) != 0;
    var r = new DatabaseReaction();
    r.addReactant(chain(n, opening, methyl, (mask & 16) != 0, rename));
    r.addProduct(chain(n, !opening, methyl, (mask & 32) != 0, rename));
    return r;
  }

  private static List<String> panel(boolean child) throws Exception {
    if (!child) return observe(ClassifierCarbonTest.class, cmd -> ChildJvm.launch(cmd));
    var rows = new ArrayList<String>();
    var classifier = new ReactionClassifier();
    for (int mask = 0; mask < 64; mask++) {
      for (int mode : MODES) {
        var r = electrocyclic(mask);
        var c = classify(classifier, mode, r);
        int[] ends = new int[2];
        for (int i = 0; i < 2; i++) {
          if (c.mFlashMol[0][6 + i] != 0) throw new AssertionError("terminal molecule");
          ends[i] = r.getReactant(0).getAtomMapNo(c.mFlashAtom[0][6 + i]);
        }
        Arrays.sort(ends);
        rows.add(String.join("/", c.mClassName, c.mUnitName[0], Arrays.toString(ends),
            Integer.toString(c.mIndex[0][0][1]), Integer.toString(c.mIndex[0][1][1])));
      }
    }
    return rows;
  }

  public static void main(String[] args) throws Exception {
    guard(args);
    panel(true).forEach(System.out::println);
  }

  @Test
  void electrocycles() throws Exception {
    var rows = panel(false);
    assertEquals(192, rows.size());
    int index = 0;
    for (int mask = 0; mask < 64; mask++) {
      int n = (mask & 1) == 0 ? 4 : 6;
      boolean opening = (mask & 2) != 0, methyl = (mask & 4) != 0;
      int[] ends = (mask & 8) == 0 ? new int[] {1, n} : new int[] {87 - 11 * (n - 1), 87};
      for (int mode : MODES) {
        String[] s = rows.get(index++).split("/");
        assertEquals("electrocyclic ring " + (opening ? "opening" : "closure"), s[0]);
        assertEquals((opening ? "EF" : "AC") + "'".repeat(n / 2 - 1), s[1]);
        assertEquals(Arrays.toString(ends), s[2]);
        if (mode != cIndexFullPermutation) {
          assertEquals("0", s[3]);
          assertEquals("0", s[4]);
          continue;
        }
        int first = Integer.parseInt(s[3]), second = Integer.parseInt(s[4]);
        for (int word : new int[] {first, second}) {
          assertEquals(16 + n, word >>> 27); // Intramolecular flag and ring size
          assertEquals(n == 4 ? 7 : 6, (word >>> 23) & 15); // ClassificationData C rows
          assertEquals(0, word & 1);
        }
        // Terminal carbons have two sigma neighbors and are allylic in the ring.
        // Open termini have one carbon neighbor and one pi bond. Methyl adds one sigma.
        int a = (first >>> 12) & 2047, b = (first >>> 1) & 2047;
        int terminal = opening ? (2 << 8) + 1 : (1 << 8) + 8;
        assertEquals(terminal, Math.min(a, b));
        assertEquals(terminal + (methyl ? 256 : 0), Math.max(a, b));
        assertEquals(a, (second >>> 1) & 2047);
        assertEquals(b, (second >>> 12) & 2047);
      }
    }
  }
}
