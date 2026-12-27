import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.io.*;
import java.lang.management.ManagementFactory;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.*;

/** One fresh JVM per configuration. Each worker owns its input and output files. */
public class RecordBench {
  static byte[] convert(byte[] input) throws IOException {
    var output = new ByteArrayOutputStream();
    try (var reader = new BufferedReader(new InputStreamReader(
            new ByteArrayInputStream(input), StandardCharsets.UTF_8));
        var writer = new BufferedWriter(new OutputStreamWriter(output, StandardCharsets.UTF_8))) {
      for (String row; (row = reader.readLine()) != null; ) {
        int index = row.indexOf('\t');
        DomainBench.check(index > 0, "record ID");
        var m = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES)
            .parseMolecule(row.substring(index + 1));
        DomainBench.check(m != null, "invalid molecule");
        m.ensureHelperArrays(Molecule.cHelperRings);
        writer.write(row, 0, index + 1);
        writer.write(m.getIDCode());
        writer.write('\n');
      }
    }
    return output.toByteArray();
  }

  static Runnable task(String domain, byte[] input, byte[] expected, Path directory)
      throws IOException {
    boolean memory = domain.equals("memory");
    Path source = directory.resolve("source.tsv");
    Path target = directory.resolve("target.tsv");
    if (!memory) Files.write(source, input);
    return () -> {
      try {
        byte[] bytes = memory ? input : Files.readAllBytes(source);
        if (!domain.equals("copy")) bytes = convert(bytes);
        if (!memory) {
          Files.write(target, bytes);
          bytes = Files.readAllBytes(target);
        }
        DomainBench.check(Arrays.equals(expected, bytes), "changed record, order or count");
      } catch (IOException e) {
        throw new UncheckedIOException(e);
      }
    };
  }

  public static void main(String[] args) throws Exception {
    long start = System.nanoTime();
    long uptime = ManagementFactory.getRuntimeMXBean().getUptime();
    var gson = new Gson();
    var plan = gson.fromJson(Files.readString(Path.of(args[0])), DomainBench.Plan.class);
    String domain = args[1];
    int workers = Integer.parseInt(args[2]);
    Path dir = Path.of(args[3]);
    int count = plan.operationsPerWorkerBatch().get(domain);
    byte[] input = Files.readAllBytes(dir.resolve("input.tsv"));
    byte[] expected = domain.equals("copy") ? input : Files.readAllBytes(dir.resolve("codes.tsv"));
    DomainBench.check(Set.of("copy", "memory", "batch").contains(domain), "unknown domain");
    var jobs = new ArrayList<Callable<Void>>();
    for (int worker = 0; worker < workers; worker++) {
      var job = task(domain, input, expected, Files.createTempDirectory(dir, "worker"));
      job.run();
      jobs.add(Executors.callable(job, null));
    }
    var result = new TreeMap<String,Object>();
    result.put("domain", domain);
    result.put("workers", workers);
    result.put("operationsPerBatch", workers * count);
    result.put("uptimeMs", uptime);
    result.put("oracleSha256", HexFormat.of().formatHex(
        MessageDigest.getInstance("SHA-256").digest(expected)));
    result.put("preflightNs", System.nanoTime() - start);
    try (var pool = Executors.newFixedThreadPool(workers)) {
      result.put("warmupNs", DomainBench.sample(pool, jobs, plan.warmupMs(), plan.minBatches()));
      result.put("measuredNs", DomainBench.sample(pool, jobs, plan.measureMs(), plan.minBatches()));
    }
    String peak = Files.readAllLines(Path.of("/proc/self/status")).stream()
        .filter(s -> s.startsWith("VmHWM:")).findFirst().orElseThrow();
    result.put("peakRssKiB", Long.parseLong(peak.split("\\s+")[1]));
    System.out.println(gson.toJson(result));
  }
}
