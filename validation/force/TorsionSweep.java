import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.EnergyTerm;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import java.io.BufferedWriter;
import java.io.DataOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.security.DigestOutputStream;
import java.security.MessageDigest;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Whole-molecule diagnostic for force-004. See docs/torsion-sweep.md. */
public final class TorsionSweep {
  private static final String[] SMILES = {
    "C",
    "CCO",
    "CCCC",
    "CC(C)N",
    "C1CCCCC1",
    "C1CCCC1",
    "C=CC=C",
    "CC(=O)O",
    "CC(=O)NC",
    "C=CC(=O)N",
    "c1ccccc1",
    "c1ccncc1",
    "CC(=O)Nc1ccccc1",
    "CC(=O)Nc1sccc1",
    "O=CC1CC1",
    "C1CC1c1ccccc1",
    "CSSC",
    "COOC",
    "C[NH3+]",
    "CC(=O)[O-]"
  };
  private static final String[] VARIANTS = {MMFF94, MMFF94S, MMFF94SPLUS};

  // Last term in the force field. Observe the accumulator before scaling, adding nothing.
  private static final class Monitor implements EnergyTerm {
    double[] raw;
    int calls, large;

    public double getEnergy(double[] p) {
      return 0;
    }

    public double getEnergy(double[] p, StringBuilder detail, String id, boolean skip) {
      return 0;
    }

    public void getGradient(double[] p, double[] g) {
      raw = g.clone();
      calls++;
      // The optimizer tests the largest signed component after multiplying by 0.1.
      for (double x : g)
        if (x * 0.1 > 10) {
          large++;
          break;
        }
    }
  }

  private static double[] positions(ForceFieldMMFF94 field) {
    double[] p = new double[field.size() * 3];
    field.getState(p);
    return p;
  }

  private record State(double energy, double[] p, double[] raw, double[] scaled, double error) {
    String tsv() {
      return energy
          + "\t"
          + Arrays.toString(p)
          + "\t"
          + Arrays.toString(raw)
          + "\t"
          + Arrays.toString(scaled)
          + "\t"
          + error;
    }

    void write(DataOutputStream out) throws IOException {
      out.writeDouble(energy);
      for (double x : p) out.writeDouble(x);
      for (double x : raw) out.writeDouble(x);
    }
  }

  private static State measure(ForceFieldMMFF94 field, Monitor monitor) {
    double[] p = positions(field);
    double[] scaled = new double[p.length];
    field.addGradient(scaled);
    double[] raw = monitor.raw;
    double error = 0;
    double h = 1e-5;
    for (int i = 0; i < p.length; i++) {
      double old = p[i];
      p[i] = old + h;
      double high = field.getTotalEnergy(p);
      p[i] = old - h;
      double low = field.getTotalEnergy(p);
      p[i] = old;
      error = Math.max(error, Math.abs((high - low) / (2 * h) - raw[i]));
      if (!Double.isFinite(p[i]) || !Double.isFinite(scaled[i]) || !Double.isFinite(error))
        throw new IllegalStateException("Non-finite coordinate or derivative at " + i);
    }
    double e = field.getTotalEnergy(p);
    if (!Double.isFinite(e)) throw new IllegalStateException("Non-finite energy");
    return new State(e, p, raw, scaled, error);
  }

  private static final class Summary {
    int above;
    double worst, maxGradient;

    void include(State s) {
      if (s.error > 1e-6) above++;
      worst = Math.max(worst, s.error);
      for (double x : s.raw) maxGradient = Math.max(maxGradient, Math.abs(x));
    }

    void print(String phase) {
      System.out.printf(
          Locale.ROOT,
          "%s max_abs_gradient=%.9g max_abs_error=%.9g cases_error_gt_1e-6=%d%n",
          phase,
          maxGradient,
          worst,
          above);
    }
  }

  private static ForceFieldMMFF94 field(StereoMolecule base, String variant, double dz)
      throws Exception {
    var copy = new StereoMolecule(base);
    copy.setAtomZ(0, copy.getAtomZ(0) + dz);
    return new ForceFieldMMFF94(copy, variant);
  }

  private static void run(boolean control, BufferedWriter rows) throws Exception {
    var starts = MessageDigest.getInstance("SHA-256");
    var stream = MessageDigest.getInstance("SHA-256");
    var startBytes =
        new DataOutputStream(new DigestOutputStream(OutputStream.nullOutputStream(), starts));
    var bytes =
        new DataOutputStream(new DigestOutputStream(OutputStream.nullOutputStream(), stream));
    var initial = new Summary();
    var terminal = new Summary();
    Map<Integer, Integer> statuses = new TreeMap<>();
    int cases = 0, components = 0, calls = 0, twoPass = 0, increases = 0;
    for (String variant : VARIANTS) initialize(variant);
    for (String smiles : SMILES)
      for (long seed : new long[] {7, 42, 53}) {
        var conformer =
            new ConformerGenerator(seed, null, false)
                .getOneConformer(new SmilesParser().parseMolecule(smiles));
        if (conformer == null)
          throw new IllegalStateException("Conformer unavailable for " + smiles + " seed " + seed);
        var base = conformer.toMolecule();
        for (String variant : VARIANTS)
          for (double dz : new double[] {0, 5e-6, 0.15}) {
            String key = smiles + " " + seed + " " + variant + " " + dz;
            var f = field(base, variant, dz);
            var monitor = new Monitor();
            f.addEnergyTerm(monitor);
            State a = measure(f, monitor);
            monitor.calls = monitor.large = 0;
            int status = f.minimise(500, 1e-4, 1e-6);
            int n = monitor.calls;
            int big = monitor.large;
            State b = measure(f, monitor);

            if (control) {
              var plain = field(base, variant, dz);
              int code = plain.minimise(500, 1e-4, 1e-6);
              double[] p = positions(plain);
              if (code != status
                  || !Arrays.equals(p, b.p)
                  || Double.compare(plain.getTotalEnergy(p), b.energy) != 0)
                throw new IllegalStateException("Observer changed outcome for " + key);
            }

            if (rows != null)
              rows.write(
                  key + "\t" + a.tsv() + "\t" + status + "\t" + n + "\t" + big + "\t" + b.tsv()
                      + "\n");
            for (double x : a.p) startBytes.writeDouble(x);
            a.write(bytes);
            bytes.writeInt(status);
            b.write(bytes);
            cases++;
            components += a.p.length;
            calls += n;
            if (big > 0) twoPass++;
            if (b.energy > a.energy) increases++;
            statuses.merge(status, 1, Integer::sum);
            initial.include(a);
            terminal.include(b);
          }
      }
    System.out.printf(
        Locale.ROOT,
        "cases=%d components_per_endpoint=%d statuses=%s energy_increases=%d plain_controls=%d%n",
        cases,
        components,
        statuses,
        increases,
        control ? cases : 0);
    System.out.printf(
        Locale.ROOT, "optimizer_gradient_calls=%d two_pass_cases=%d%n", calls, twoPass);
    initial.print("initial");
    terminal.print("final");
    System.out.println("starts_sha256=" + HexFormat.of().formatHex(starts.digest()));
    System.out.println("stream_sha256=" + HexFormat.of().formatHex(stream.digest()));
    if (statuses.getOrDefault(0, 0) != cases)
      throw new IllegalStateException("Unsuccessful minimization");
  }

  public static void main(String[] args) throws Exception {
    boolean control = false;
    Path output = null;
    for (int i = 0; i < args.length; i++) {
      if (args[i].equals("--control") && !control) control = true;
      else if (args[i].equals("--tsv")
          && output == null
          && i + 1 < args.length
          && !args[i + 1].startsWith("--")) output = Path.of(args[++i]);
      else throw new IllegalArgumentException("Usage: TorsionSweep [--control] [--tsv FILE]");
    }
    try (var rows =
        output == null ? null : Files.newBufferedWriter(output, StandardOpenOption.CREATE_NEW)) {
      run(control, rows);
    }
  }
}
