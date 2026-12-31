import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.KabschAlignment;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.google.gson.Gson;
import java.lang.management.ManagementFactory;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.*;

/** One JVM per workload and worker count. Each worker owns its mutable inputs. */
public class DomainBench {
  record Example(String smiles, int carbonyl) {}
  record Plan(int warmupMs, int measureMs, int minBatches, Map<String,Integer> operationsPerWorkerBatch,
              double[][] waterAngstrom, long[][] waterExpected,
              String[] alcohols, int[] isotopeOrbits, String[][] stereoPairs, Example[] molecules, double[][] rigidReferenceAngstrom) {}
  record Job(Runnable operation, String checksum) {}

  static void check(boolean ok, String name) {
    if (!ok) throw new AssertionError(name);
  }

  static String digest(Object results) throws Exception {
    byte[] data = new Gson().toJson(results).getBytes(StandardCharsets.UTF_8);
    return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data));
  }

  static StereoMolecule parse(String s) {
    var m = new SmilesParser().parseMolecule(s);
    check(m != null && m.getAllAtoms() > 0, s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static Job search(StereoMolecule[] targets, Example[] examples, int count) throws Exception {
    var engine = new SSSearcher();
    var query = parse("C=O");
    query.setFragment(true);
    int[] hits = Arrays.stream(examples).mapToInt(Example::carbonyl).toArray();
    return new Job(() -> {
      for (int i = 0; i < count; i++) {
        int j = i % targets.length;
        engine.setMol(query, targets[j]);
        int found = engine.findFragmentInMolecule(SSSearcher.cCountModeRigorous,
            SSSearcher.cDefaultMatchMode);
        check(found == hits[j], "carbonyl count");
      }
    }, digest(hits));
  }

  static Job fingerprint(StereoMolecule[] targets, int count) throws Exception {
    var handler = new DescriptorHandlerLongFFP512();
    check("1.2.1".equals(handler.getVersion()), "FFP version");
    // Check packing against direct key searches outside timing, including unused bits.
    var words = new long[targets.length][8];
    for (int i = 0; i < targets.length; i++) {
      for (int key = 0; key < SSSearcherWithIndex.getNoOfKeys(); key++) {
        var s = new SSSearcher();
        s.setMol(SSSearcherWithIndex.getKeyFragment(key), targets[i]);
        if (s.isFragmentInMolecule(SSSearcher.cIndexMatchMode))
          words[i][key / 64] |= Long.MIN_VALUE >>> (key % 64);
      }
    }
    check(!Arrays.equals(words[0], words[1]), "FFP negative control");
    return new Job(() -> {
      for (int i = 0; i < count; i++) {
        int j = i % targets.length;
        check(Arrays.equals(words[j], handler.createDescriptor(targets[j])), "FFP words");
      }
    }, digest(words));
  }

  static Job alignment(double[][] xyz, int count) throws Exception {
    var fixed = new Coordinates[xyz.length];
    var moving = new Coordinates[xyz.length];
    int[][] mapping = new int[xyz.length][2];
    for (int i = 0; i < xyz.length; i++) {
      fixed[i] = new Coordinates();
      moving[i] = new Coordinates();
      mapping[i][0] = mapping[i][1] = i;
    }
    var fit = new KabschAlignment(fixed, moving, mapping);
    return new Job(() -> {
      for (int n = 0; n < count; n++) {
        for (int j = 0; j < xyz.length; j++) {
          double[] v = xyz[j];
          fixed[j].set(v[0], v[1], v[2]);
          moving[j].set(v[2]+5, v[0]-3, v[1]+7);
        }
        fit.align();
        for (int j = 0; j < xyz.length; j++) {
          double[] v = xyz[j];
          Coordinates c = moving[j];
          check(Math.abs(v[0]-c.x) <= 1e-10 && Math.abs(v[1]-c.y) <= 1e-10
              && Math.abs(v[2]-c.z) <= 1e-10, "rigid fit");
        }
      }
    }, digest(xyz));
  }

  // Each row is one identity. Class numbers are fixed by first appearance.
  static Job stereo(String[][] pairs, int count) throws Exception {
    var inputs = Arrays.stream(pairs).flatMap(Arrays::stream)
        .map(DomainBench::parse).toArray(StereoMolecule[]::new);
    check(inputs.length == 16 && count % inputs.length == 0, "partial stereo panel");
    int[] classes = new int[inputs.length];
    for (int i = 0; i < inputs.length; i++) classes[i] = i / 2;
    return new Job(() -> {
      for (int start = 0; start < count; start += inputs.length) {
        var seen = new HashMap<String,Integer>();
        for (int i = 0; i < inputs.length; i++) {
          String id = new Canonizer(inputs[i]).getIDCode();
          check(id != null && !id.isEmpty(), "empty IDCode");
          int label = seen.computeIfAbsent(id, ignored -> seen.size());
          check(label == classes[i], "stereo partition");
        }
      }
    }, digest(classes));
  }

  // Each timed operation labels one carbon and restores its natural mass.
  static Job isotope(String[] panel, int[] expected, int count) throws Exception {
    check(panel.length == 4 && expected.length == 16 && count % 16 == 0, "partial isotope panel");
    var inputs = Arrays.stream(panel).map(DomainBench::parse).toArray(StereoMolecule[]::new);
    var base = new String[4];
    var labelled = new String[16];
    var classes = new int[16];
    var seen = new HashMap<String,Integer>();
    for (int i = 0; i < 4; i++) {
      var m = inputs[i];
      check(m.getAtoms() == 5 && m.getAtomicNo(0) == 8, "alcohol");
      base[i] = m.getIDCode();
      check(base[i] != null && !base[i].isEmpty(), "base ID");
      for (int j = 1; j <= 4; j++) {
        int k = 4 * i + j - 1;
        var fresh = parse(panel[i]);
        check(fresh.getAtomicNo(j) == 6 && fresh.getAtomMass(j) == 0, "carbon site");
        fresh.setAtomMass(j, 13);
        String id = fresh.getIDCode();
        check(id != null && !id.isEmpty() && !id.equals(base[i]), "isotope ID");
        classes[k] = seen.computeIfAbsent(id, ignored -> seen.size());
        check(classes[k] == expected[k], "carbon site orbit");
        labelled[k] = id;
      }
    }
    return new Job(() -> {
      for (int i = 0; i < count; i++) {
        int k = i % 16, row = k / 4, atom = k % 4 + 1;
        var m = inputs[row];
        m.setAtomMass(atom, 13);
        check(labelled[k].equals(m.getIDCode()), "isotope edit");
        m.setAtomMass(atom, 0);
        check(base[row].equals(m.getIDCode()), "isotope restoration");
      }
    }, digest(classes));
  }

  static Job water(double[][] points, long[][] expected, int count) throws Exception {
    check(points.length == 8 && expected.length == 8 && count % 8 == 0, "partial water panel");
    var mol = new StereoMolecule();
    int oxygen = mol.addAtom(8);
    mol.addBond(oxygen, mol.addAtom(1), Molecule.cBondTypeSingle);
    mol.addBond(oxygen, mol.addAtom(1), Molecule.cBondTypeSingle);
    mol.ensureHelperArrays(Molecule.cHelperRings);
    var field = new ForceFieldMMFF94(mol, ForceFieldMMFF94.MMFF94);
    var gradient = new double[9];
    return new Job(() -> {
      for (int n = 0; n < count; n++) {
        int j = n % points.length;
        field.setState(points[j]);
        check(Math.abs(field.getTotalEnergy() - expected[j][0] / 1e11) < 1e-10, "water energy");
        Arrays.fill(gradient, 0);
        field.addGradient(gradient);
        // On these small slopes the optimizer stores 0.1 times the energy gradient.
        for (int i = 0; i < gradient.length; i++)
          check(Math.abs(gradient[i] * 10 - expected[j][i + 1] / 1e8) < 1e-6, "water gradient");
      }
    }, digest(expected));
  }

  static Job job(Plan plan, String domain, int count) throws Exception {
    if (domain.equals("mmffWater")) return water(plan.waterAngstrom, plan.waterExpected, count);
    if (domain.equals("isotopeEdit")) return isotope(plan.alcohols, plan.isotopeOrbits, count);
    if (domain.equals("stereo")) return stereo(plan.stereoPairs, count);
    if (domain.equals("rigidFit")) return alignment(plan.rigidReferenceAngstrom, count);
    var targets = Arrays.stream(plan.molecules).map(e -> parse(e.smiles)).toArray(StereoMolecule[]::new);
    return switch (domain) {
      case "ffp512" -> fingerprint(targets, count);
      case "carbonyl" -> search(targets, plan.molecules, count);
      default -> throw new IllegalArgumentException(domain);
    };
  }

  static List<Long> sample(ExecutorService pool, List<Callable<Void>> jobs, int ms, int min)
      throws Exception {
    var times = new ArrayList<Long>();
    long total = 0;
    while (total < ms * 1_000_000L || times.size() < min) {
      long start = System.nanoTime();
      for (var result : pool.invokeAll(jobs)) result.get();
      long elapsed = System.nanoTime() - start;
      times.add(elapsed);
      total += elapsed;
    }
    return times;
  }

  public static void main(String[] args) throws Exception {
    long start = System.nanoTime();
    var gson = new Gson();
    var plan = gson.fromJson(Files.readString(Path.of(args[0])), Plan.class);
    String domain = args[1];
    if (domain.equals("verify-keys")) {
      // Replay direct key membership outside the measured workers.
      System.out.println(job(plan, "ffp512", 0).checksum);
      return;
    }
    if (domain.equals("mmffWater")) ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    int workers = Integer.parseInt(args[2]);
    int count = plan.operationsPerWorkerBatch.get(domain);
    var jobs = new ArrayList<Callable<Void>>();
    var hashes = new HashSet<String>();
    for (int i = 0; i < workers; i++) {
      var task = job(plan, domain, count);
      task.operation.run();
      jobs.add(Executors.callable(task.operation, null));
      hashes.add(task.checksum);
    }
    check(hashes.size() == 1, "inconsistent worker oracles");
    var output = new LinkedHashMap<String,Object>();
    output.put("domain", domain);
    output.put("workers", workers);
    output.put("operationsPerBatch", workers * count);
    output.put("oracleSha256", hashes.iterator().next());
    output.put("preflightNs", System.nanoTime() - start);
    try (var pool = Executors.newFixedThreadPool(workers)) {
      output.put("warmupNs", sample(pool, jobs, plan.warmupMs, plan.minBatches));
      output.put("measuredNs", sample(pool, jobs, plan.measureMs, plan.minBatches));
    }
    String peak = Files.readAllLines(Path.of("/proc/self/status")).stream()
        .filter(s -> s.startsWith("VmHWM:")).findFirst().orElseThrow();
    output.put("peakRssKiB", Long.parseLong(peak.split("\\s+")[1]));
    output.put("gc", ManagementFactory.getGarbageCollectorMXBeans().stream()
        .map(b -> Map.of("name", b.getName(), "collections", b.getCollectionCount(),
            "ms", b.getCollectionTime())).toList());
    System.out.println(gson.toJson(output));
  }
}
