import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.*;
import java.util.concurrent.locks.LockSupport;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.openmolecules.chem.conf.gen.*;

@ResourceLock("java.lang.System.out")
@ResourceLock("java.lang.System.err")
class RigidFragmentStateTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static StereoMolecule molecule(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.setHydrogenProtection(true);
    m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
    return m;
  }

  private static RigidFragment build(RigidFragmentProvider p, String smiles) {
    var m = molecule(smiles);
    return p.createFragment(m, new int[m.getAllAtoms()], 0);
  }

  private static final class Controlled extends RigidFragmentProvider {
    final double[] energies;
    int calls;

    Controlled(double... energy) {
      super(123, null, true);
      energies = energy;
    }

    @Override
    public void forceFieldInitialize() {}

    @Override
    public boolean forceFieldAllowsOpenValences() {
      return true;
    }

    @Override
    public double forceFieldMinimize(StereoMolecule m) {
      return energies[calls++ % energies.length];
    }
  }

  @Test
  void fallback() {
    var reference = build(new RigidFragmentProvider(123, null, false), "C1CCCCC1");
    var failed = build(new Controlled(Double.NaN), "C1CCCCC1");
    assertEquals(2, reference.getConformerCount());
    assertEquals(2, failed.getConformerCount());
    double sum = 0;
    for (int i = 0; i < 2; i++) {
      assertEquals(reference.getConformerLikelihood(i), failed.getConformerLikelihood(i));
      sum += failed.getConformerLikelihood(i);
    }
    assertEquals(1, sum, 1e-12);
    var only = build(new Controlled(0, 3), "C1CCCCC1");
    assertEquals(1, only.getConformerCount());
    assertEquals(1, only.getConformerLikelihood(0));
    assertEquals(0, only.getConformer(0).getEnergy());
    var tied = build(new Controlled(4), "C1CCCCC1");
    assertEquals(.5, tied.getConformerLikelihood(0));
    assertEquals(.5, tied.getConformerLikelihood(1));
  }

  // rigidfragment-001
  @Test
  void energyOrder() {
    for (double offset : new double[] {0, 16}) {
      var p = new Controlled(offset, offset + 1.36);
      var fragment = build(p, "C1CCCCC1");
      assertEquals(2, p.calls);
      assertEquals(offset, fragment.getConformer(0).getEnergy());
      assertEquals(offset + 1.36, fragment.getConformer(1).getEnergy());
      assertEquals((PIN ? 1 : 10) / 11., fragment.getConformerLikelihood(0), 1e-12);
      assertEquals((PIN ? 10 : 1) / 11., fragment.getConformerLikelihood(1), 1e-12);
      assertEquals(PIN ? 1 : 0, fragment.getMostLikelyConformerIndex());
    }
    var p = new Controlled(1.36, Double.NaN, 0, 8, 2.72, Double.NaN, 8, 8);
    var cache = RigidFragmentCache.createInstance(null);
    p.setCache(cache);
    var ring = build(p, "C1CCCCCCC1");
    assertEquals(8, p.calls);
    assertEquals(3, ring.getConformerCount());
    var hit = build(p, "C1CCCCCCC1");
    assertEquals(8, p.calls);
    assertEquals(1, cache.getHitCount());
    int[] weights = {10, 100, 1};
    double[] energies = {1.36, 0, 2.72};
    for (int i = 0; i < 3; i++) {
      assertEquals(energies[i], ring.getConformer(i).getEnergy());
      assertEquals(weights[PIN ? 2 - i : i] / 111., ring.getConformerLikelihood(i), 1e-12);
      assertEquals(ring.getConformerLikelihood(i), hit.getConformerLikelihood(i));
      for (int atom = 0; atom < ring.getCoreSize(); atom++)
        assertEquals(
            0, ring.getCoreCoordinates(i, atom).distance(hit.getCoreCoordinates(i, atom)), 1e-12);
    }
    var provider = new RigidFragmentProvider(123, null, true);
    assertTrue(provider.forceFieldAllowsOpenValences());
    var real = build(provider, "C1CCCCCCC1");
    int n = real.getConformerCount();
    assertTrue(n >= 2);
    double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
    double sum = 0;
    for (int i = 0; i < n; i++) {
      double e = real.getConformer(i).getEnergy();
      low = Math.min(low, e);
      high = Math.max(high, e);
      sum += real.getConformerLikelihood(i);
      int position = PIN ? n - 1 - i : i;
      int reference = PIN ? n - 1 : 0;
      double ratio = real.getConformerLikelihood(position) / real.getConformerLikelihood(reference);
      assertEquals(Math.pow(10, (real.getConformer(0).getEnergy() - e) / 1.36), ratio, 1e-12);
    }
    assertTrue(high - low > .5);
    assertEquals(1, sum, 1e-12);
  }

  private static RigidFragmentCache populated() {
    var c = RigidFragmentCache.createInstance(null);
    var m = new SmilesParser().parseMolecule("NCO");
    Coordinates[][] xyz = {
      {new Coordinates(), new Coordinates(1.4, 0, 0), new Coordinates(1.4, 1.3, .4)},
      {new Coordinates(), new Coordinates(1.5, 0, 0), new Coordinates(1.5, .7, -1.3)}
    };
    c.put(m.getIDCode(), new RigidFragmentCache.CacheEntry(xyz, new double[] {.25, .75}));
    return c;
  }

  private static String key(RigidFragmentCache c) {
    return c.keySet().iterator().next();
  }

  @Test
  void cacheCounters() throws IOException {
    var c = populated();
    var name = key(c);
    var untouched = populated();
    var other = untouched.get(key(untouched));
    c.setMaxEntryCount(1);
    assertFalse(c.canAddEntry());
    c.put("absent", other);
    assertEquals(1, c.size());
    assertNull(c.get("absent"));
    var present = c.get(name);
    assertEquals(0, present.compareTo(other));
    assertSame(present, c.get(name));
    assertTrue(present.compareTo(other) > 0);
    c.increaseNonCachableCount();
    assertEquals(1, c.getNonCachableCount());
    assertEquals(2, c.getHitCount());
    assertEquals(3, c.getRequestCount());
    assertEquals(2. / 3, c.getHitQuote());
    Path out = dir.resolve("hits.txt");
    assertTrue(c.serializeCache(out.toString(), 3));
    assertEquals(0, Files.size(out));
    assertTrue(c.serializeCache(out.toString(), 2));
    assertEquals(6, Files.readAllLines(out).size());
    assertEquals(3, c.getRequestCount());
    c.resetAllCounters();
    assertEquals(0, c.getNonCachableCount());
    assertEquals(0, c.getHitCount());
    assertEquals(0, c.getRequestCount());
    assertTrue(c.serializeCache(out.toString(), 2));
    assertEquals(6, Files.readAllLines(out).size());
  }

  private Path file(boolean zip) throws IOException {
    var c = populated();
    var text = dir.resolve("data.txt");
    assertTrue(c.serializeCache(text.toString(), 0));
    if (!zip) return text;
    var path = dir.resolve("data.zip");
    try (var out = new ZipOutputStream(Files.newOutputStream(path))) {
      out.putNextEntry(new ZipEntry("data.txt"));
      Files.copy(text, out);
      out.closeEntry();
    }
    return path;
  }

  @Test
  void storedCoordinates() throws IOException {
    for (boolean zip : new boolean[] {false, true}) {
      var path = file(zip);
      var cache = RigidFragmentCache.createInstance(path.toString());
      assertEquals(1, cache.size());
      var entry = cache.get(key(cache));
      cache.loadCache(path.toString());
      assertSame(entry, cache.get(key(cache)));
      Path table = dir.resolve("data.tsv");
      assertTrue(cache.writeTabDelimitedTable(table.toString()));
      var rows = Files.readAllLines(table);
      assertEquals(3, rows.size());
      for (int i = 0; i < 2; i++) {
        String[] columns = rows.get(i + 1).split("\t");
        assertEquals(6, columns.length);
        assertEquals(i + 1, Integer.parseInt(columns[1]));
        assertEquals(2, Integer.parseInt(columns[2]));
        assertEquals(key(cache), columns[3]);
        assertEquals(i == 0 ? .25 : .75, Double.parseDouble(columns[5]));
        var m =
            new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(columns[3], columns[4]);
        assertEquals(3, m.getAllAtoms());
        assertEquals(
            i == 0 ? 1.4 : 1.5, m.getAtomCoordinates(0).distance(m.getAtomCoordinates(1)), .003);
        assertEquals(i == 0 ? .4 : -1.3, m.getAtomZ(2), .003);
      }
      assertEquals(2, cache.getRequestCount());
    }
  }

  // rigidfragment-003
  @Test
  void retryLoad() throws IOException {
    for (boolean zip : new boolean[] {false, true}) {
      var path = file(zip);
      var cache = RigidFragmentCache.createInstance(path.toString());
      assertEquals(1, cache.size());
      cache.clear();
      assertTrue(cache.isEmpty());
      cache.loadCache(path.toString());
      assertEquals(PIN ? 0 : 1, cache.size());
      var retry = RigidFragmentCache.createInstance(null);
      var missing = dir.resolve(zip ? "later.zip" : "later.txt");
      var original = System.err;
      var error = new ByteArrayOutputStream();
      try (var sink = new PrintStream(error)) {
        System.setErr(sink);
        retry.loadCache(missing.toString());
      } finally {
        System.setErr(original);
      }
      assertTrue(error.toString().contains("FileNotFoundException"));
      assertTrue(retry.isEmpty());
      Files.copy(path, missing);
      retry.loadCache(missing.toString());
      assertEquals(PIN ? 0 : 1, retry.size());
    }
  }

  private static class Counting extends RigidFragmentProvider {
    final Thread producer;
    final AtomicInteger received = new AtomicInteger();
    final AtomicBoolean timeout = new AtomicBoolean();

    Counting(boolean pause) {
      super(123, null, false);
      producer = pause ? Thread.currentThread() : null;
    }

    @Override
    public RigidFragment createFragment(StereoMolecule m, int[] map, int index) {
      if (index == 0) {
        received.incrementAndGet();
        if (producer != null) {
          // Four records fit into the two workers' queue. Delay processing until
          // the producer joins, or until the unpatched producer interrupts us.
          long start = System.nanoTime();
          while (!Thread.currentThread().isInterrupted()
              && producer.getState() != Thread.State.WAITING) {
            if (System.nanoTime() - start > 5_000_000_000L) {
              timeout.set(true);
              break;
            }
            LockSupport.parkNanos(100_000L);
          }
        }
      }
      return super.createFragment(m, map, index);
    }
  }

  private RigidFragmentCache batch(int threads, int count, int limit, Counting provider)
      throws IOException {
    var sdf = dir.resolve("test.sdf");
    var molecule = new SmilesParser().parseMolecule("CCCC");
    Files.writeString(sdf, (new MolfileCreator(molecule).getMolfile() + "$$$$\n").repeat(count));
    var previous = System.out;
    try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
      System.setOut(sink);
      return RigidFragmentCache.createCache(
          new String[] {sdf.toString()}, dir.toString(), threads, false, limit, provider);
    } finally {
      System.setOut(previous);
    }
  }

  @Test
  void singleWorker() throws IOException {
    var p = new Counting(false);
    var cache = batch(1, 4, 3, p);
    assertEquals(3, p.received.get());
    assertFalse(cache.isEmpty());
    for (int k : new int[] {1, 2, 3, 5, 10})
      assertTrue(Files.isRegularFile(dir.resolve("cache_" + k + ".txt")));
    assertEquals(
        cache.keySet(),
        RigidFragmentCache.createInstance(dir.resolve("cache_1.txt").toString()).keySet());
  }

  // rigidfragment-002
  @Test
  void workerCompletion() throws IOException {
    var p = new Counting(true);
    var cache = batch(2, 4, 4, p);
    assertFalse(p.timeout.get());
    if (PIN) {
      assertTrue(p.received.get() < 4);
    } else {
      assertEquals(4, p.received.get());
      assertFalse(cache.isEmpty());
      assertEquals(
          cache.keySet(),
          RigidFragmentCache.createInstance(dir.resolve("cache_1.txt").toString()).keySet());
      for (int limit : new int[] {0, 1, 3, 4, 5, 13}) {
        var q = new Counting(false);
        batch(2, 13, limit, q);
        assertEquals(limit, q.received.get());
      }
    }
  }
}
