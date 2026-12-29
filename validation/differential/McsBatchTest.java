import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class McsBatchTest {
  private static final boolean PIN = true;
  @TempDir Path temp;

  @Test
  void commonChain() throws Exception {
    check("pair");
  }

  @Test
  void batchReuse() throws Exception {
    check("empty");
  }

  private void check(String mode) throws Exception {
    var paths = new LinkedHashSet<String>();
    for (Class<?> type :
        List.of(
            Probe.class,
            org.junit.jupiter.api.Assertions.class,
            ExhaustiveMCSGeneratorParallel.class,
            MCS.class,
            StereoMolecule.class))
      paths.add(
          Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Path log = temp.resolve("probe.log");
    var p =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-ea",
                "-Xmx160m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                String.join(File.pathSeparator, paths),
                Probe.class.getName(),
                mode)
            .directory(temp.toFile())
            .redirectErrorStream(true)
            .redirectOutput(log.toFile())
            .start();
    try {
      assertTrue(p.waitFor(90, TimeUnit.SECONDS), () -> "MCS child timed out");
      String output = Files.readString(log);
      assertEquals(0, p.exitValue(), output);
      assertFalse(output.contains("Exception"), output);
      assertTrue(output.contains("validated " + mode), output);
    } finally {
      if (p.isAlive()) p.destroyForcibly().waitFor();
    }
  }

  public static class Probe {
    private static StereoMolecule molecule(String smiles) {
      var parser = new SmilesParser();
      parser.setRandomSeed(84);
      return parser.parseMolecule(smiles);
    }

    private static String chain(StereoMolecule m) {
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      int n = m.getAtoms(), start = -1;
      assertEquals(n - 1, m.getBonds());
      for (int b = 0; b < m.getBonds(); b++) assertEquals(1, m.getBondOrder(b));
      for (int a = 0; a < n; a++) {
        assertEquals(0, m.getAtomCharge(a));
        assertTrue(m.getConnAtoms(a) == 1 || m.getConnAtoms(a) == 2);
        if (m.getConnAtoms(a) == 1 && (start < 0 || m.getAtomicNo(a) == 6)) start = a;
      }
      StringBuilder labels = new StringBuilder();
      int prev = -1, current = start;
      while (current >= 0) {
        assertTrue(labels.length() < n);
        labels.append(
            switch (m.getAtomicNo(current)) {
              case 6 -> 'C';
              case 7 -> 'N';
              case 8 -> 'O';
              default -> throw new AssertionError();
            });
        int next = -1;
        for (int i = 0; i < m.getConnAtoms(current); i++)
          if (m.getConnAtom(current, i) != prev) next = m.getConnAtom(current, i);
        prev = current;
        current = next;
      }
      assertEquals(n, labels.length());
      return labels.toString();
    }

    private static List<String> results(ExhaustiveMCSGeneratorParallel search, String... smiles)
        throws Exception {
      List<StereoMolecule> input = Arrays.stream(smiles).map(Probe::molecule).toList();
      return search.process(input, new File(".")).stream().map(Probe::chain).sorted().toList();
    }

    public static void main(String[] args) throws Exception {
      var search = new ExhaustiveMCSGeneratorParallel(MCS.PAR_CLEAVE_RINGS);
      switch (args[0]) {
        case "pair" ->
            assertEquals(List.of("CCCC", "CCCCN", "CCCCO"), results(search, "CCCCO", "CCCCN"));
        case "empty" -> {
          assertEquals(List.of("CCCC"), results(search, "CCCC"));
          assertEquals(PIN ? List.of("CCCC") : List.of(), results(search));
        }
        case "again" -> {
          assertEquals(List.of("CCCC", "CCCCN", "CCCCO"), results(search, "CCCCO", "CCCCN"));
          assertEquals(List.of("OOOO"), results(search, "OOOO"));
        }
        default -> throw new IllegalArgumentException();
      }
      System.out.println("validated " + args[0]);
    }
  }
}
