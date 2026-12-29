import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Clusterer;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DescriptorClusterTest {
  private static final boolean PIN = true;
  @TempDir Path tmp;

  static Clusterer<long[]> clusters(int... bits) {
    long[][] fp = new long[bits.length][8];
    for (int i=0; i<bits.length; i++) fp[i][0] = bits[i];
    var result = new Clusterer<>(new DescriptorHandlerLongFFP512(),fp);
    result.setVerbose(false);
    return result;
  }

  static class Run {
    public static void main(String[] args) throws Exception {
      var c = clusters(1,2,4);
      int exit = 0;
      try {
        if (args[0].equals("cancel")) c.setThreadMaster(() -> true);
        c.cluster(args[0].equals("zero") ? 0 : .25, 2);
        if (args[0].equals("cancel")) {
          var field = Clusterer.class.getDeclaredField("mExecutor");
          field.setAccessible(true);
          var pool = (java.util.concurrent.ExecutorService)field.get(c);
          System.out.println(pool.isShutdown() ? "closed" : "open");
          pool.shutdownNow();
          if (!pool.awaitTermination(5,TimeUnit.SECONDS)) throw new AssertionError();
          return;
        }
        var groups = new HashSet<Integer>();
        int reps = 0;
        for (int i=0; i<3; i++) {
          groups.add(c.getClusterNo(i));
          if (c.isRepresentative(i)) reps++;
        }
        System.out.println(c.getClusterCount()+" "+groups.size()+" "+reps);
      } catch (RuntimeException e) {
        System.out.println(e.getClass().getSimpleName());
        exit = 2;
      }
      System.exit(exit);
    }
  }

  void run(int cpus, String mode, String expected) throws Exception {
    // Check the child's disjoint-fingerprint premise with the handler itself.
    var handler = new DescriptorHandlerLongFFP512();
    long[] a = new long[8], b = new long[8];
    a[0] = 1;
    b[0] = 2;
    assertEquals(0, handler.getSimilarity(a, b));
    assertEquals(1, handler.getSimilarity(a, a));
    var paths = new LinkedHashSet<String>();
    for (Class<?> cl : List.of(Run.class,Clusterer.class,DescriptorHandlerLongFFP512.class))
      paths.add(Path.of(cl.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Path log = tmp.resolve(mode+cpus);
    var process = new ProcessBuilder(Path.of(System.getProperty("java.home"),"bin","java").toString(),
        "-XX:ActiveProcessorCount="+cpus,"-cp",String.join(File.pathSeparator,paths),
        Run.class.getName(),mode).redirectErrorStream(true).redirectOutput(log.toFile()).start();
    try {
      assertTrue(process.waitFor(15,TimeUnit.SECONDS));
      String output = Files.readString(log).trim();
      assertEquals(expected,output);
      assertEquals(expected.endsWith("Exception") ? 2 : 0,process.exitValue());
    } finally {
      process.destroyForcibly();
      assertTrue(process.waitFor(5,TimeUnit.SECONDS));
    }
  }

  @Test
  void limits() {
    assertAll(
        () -> run(2,"cancel",PIN ? "open" : "closed"),
        () -> run(1,"positive",PIN ? "NullPointerException" : "3 3 3"),
        () -> run(1,"zero",PIN ? "ArrayIndexOutOfBoundsException" : "2 2 2"),
        () -> run(2,"zero",PIN ? "ArrayIndexOutOfBoundsException" : "2 2 2"));
  }

  @Test
  void threshold() throws Exception {
    run(2,"positive","3 3 3");
  }

  @Test
  void averageLinkage() {
    // Jaccard(A,B)=1/2, (A,C)=1/3 and (B,C)=2/3.
    // Merge B,C first. Similarity to A is now 5/12.
    for (int[] order : new int[][]{{1,3,7,8},{7,1,3,8},{8,3,1,7}}) {
      for (double threshold : new double[]{.41,.42}) {
        var c = clusters(order);
        try {
          c.cluster(threshold,-1);
        } catch (NullPointerException e) {
          // The serial pin fails during disposal, after the representative pass.
          if (Runtime.getRuntime().availableProcessors()!=1
              || !String.valueOf(e.getMessage()).contains("shutdown")
              || !e.getStackTrace()[0].getClassName().equals(Clusterer.class.getName())) throw e;
        }
        boolean merged = threshold<5.0/12;
        assertEquals(merged ? 2 : 3,c.getClusterCount());
        c.regenerateClusterNos();
        var ids = new HashSet<Integer>();
        int reps=0;
        for (int i=0;i<4;i++) {
          ids.add(c.getClusterNo(i));
          if (c.isRepresentative(i)) reps++;
          if (merged) assertEquals(order[i]==3 || order[i]==8,c.isRepresentative(i));
          for (int j=0;j<4;j++) {
            boolean same = i==j || order[i]!=8 && order[j]!=8
                && (merged || order[i]!=1 && order[j]!=1);
            assertEquals(same,c.getClusterNo(i)==c.getClusterNo(j));
            if (same) assertEquals((float)Integer.bitCount(order[i]&order[j]) /
                Integer.bitCount(order[i]|order[j]),c.getSimilarity(i,j));
          }
        }
        assertEquals(c.getClusterCount(),reps);
        assertEquals(merged ? Set.of(1,2) : Set.of(1,2,3),ids);
      }
    }
  }
}
