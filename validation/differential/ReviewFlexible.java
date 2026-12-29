import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesaflex.*;
import java.util.*;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class ReviewFlexible {
  static StereoMolecule input(String smiles, Scanner replay, boolean emit) {
    var m =
        new ConformerGenerator(32517L, null, false)
            .getOneConformer(new SmilesParser().parseMolecule(smiles))
            .toMolecule(null);

    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (emit) System.out.println(smiles + " " + m.getAllAtoms());
    if (replay != null && (!replay.next().equals(smiles) || replay.nextInt() != m.getAllAtoms()))
      throw new AssertionError();
    double[] xyz = new double[3 * m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      StringBuilder key = new StringBuilder().append(m.getAtomicNo(i));
      for (int j = 0; j < i; j++) {
        int bond = m.getBond(i, j);
        if (bond >= 0) key.append("_").append(j).append("-").append(m.getBondOrder(bond));
      }
      if (emit)
        System.out.println(key + " " + m.getAtomX(i) + " " + m.getAtomY(i) + " " + m.getAtomZ(i));
      if (replay != null) {
        if (!replay.next().equals(key.toString())) throw new AssertionError("atom order");
        m.getAtomCoordinates(i).set(replay.nextDouble(), replay.nextDouble(), replay.nextDouble());
      }
      xyz[3 * i] = m.getAtomX(i);
      xyz[3 * i + 1] = m.getAtomY(i);
      xyz[3 * i + 2] = m.getAtomZ(i);
    }
    if (!emit) System.out.println(smiles + " input coordinates " + Arrays.hashCode(xyz));
    return m;
  }

  static EvaluableFlexibleOverlap make(StereoMolecule source, double weight, double move) {
    var m = new StereoMolecule(source);
    for (int i = 0; i < m.getAllAtoms(); i++)
      m.getAtomCoordinates(i).add(new Coordinates(move, -move * .4, move * .6));
    var fit = new StereoMolecule(m);
    for (var s : List.of(m, fit)) s.ensureHelperArrays(Molecule.cHelperCIP);
    var settings = new PheSASetting();
    settings.setPpWeight(weight);
    boolean[] h = new boolean[fit.getAllAtoms()];
    Arrays.fill(h, fit.getAtoms(), h.length, true);
    var e =
        new EvaluableFlexibleOverlap(
            new PheSAAlignment(new MolecularVolume(m), new MolecularVolume(fit)),
            m,
            new Conformer(fit),
            new BondRotationHelper(fit, true),
            settings,
            h,
            new HashMap<>());
    e.setE0(1e6);
    return e;
  }

  static double sample(EvaluableFlexibleOverlap e, double[] q, int i, double step) {
    double[] next = q.clone();
    next[i] += step;
    e.setState(next);
    return e.getFGValue(new double[q.length]);
  }

  static double slope(EvaluableFlexibleOverlap e, double[] q, int i, double step) {
    return (sample(e, q, i, step) - sample(e, q, i, -step)) / (2 * step);
  }

  public static void main(String[] args) {
    boolean emit = Arrays.equals(args, new String[] {"emit"});
    Scanner replay =
        Arrays.equals(args, new String[] {"replay"})
            ? new Scanner(System.in).useLocale(Locale.ROOT)
            : null;
    int misses = 0, n = 0, unstable = 0, nonfinite = 0;
    int[] sensitive = new int[3];
    for (String s : List.of("CC", "CCOC", "NCCO", "CC(=O)O", "OCCCO")) {
      var source = input(s, replay, emit);
      if (emit) continue;
      double shape = 0, feature = 0;
      for (double weight : new double[] {0, 1, .23, .71}) {
        double previous = 0;
        double worst = 0;
        for (double move : new double[] {0, 11}) {
          var e = make(source, weight, move);
          var q = e.getState();
          System.arraycopy(new double[] {.36, -.28, .24, .13, -.29, .18}, 0, q, 0, 6);
          for (int i = 6; i < q.length; i++) q[i] += (i % 2 == 0 ? .32 : -.27);
          e.setState(q.clone());
          double[] g = new double[q.length];
          double score = e.getFGValue(g);
          if (!Double.isFinite(score)) {
            nonfinite++;
            System.out.println("nonfinite " + s + " " + weight + " " + move);
            continue;
          }
          if (!(Math.abs(score - sample(e, q, 0, 0)) < 1e-10)) throw new AssertionError();
          if (move != 0 && Math.abs(score - previous) > 1e-6)
            throw new AssertionError("shift " + s + " " + score + " " + previous);
          previous = score;
          if (weight == 0) shape = score;
          else if (weight == 1) feature = score;
          else if (Math.abs(score - ((1 - weight) * shape + weight * feature)) > 1e-6)
            throw new AssertionError("weight interpolation");
          for (int i = 0; i < q.length; i++) {
            double a = slope(e, q, i, .01), b = slope(e, q, i, .005);
            if (!(Math.abs(a - b) < .002)) unstable++;
            // A sign-flipped component on a steep slope must be rejected.
            if (Math.abs(a) > .05 && Math.abs(-g[i] - a) > .005)
              sensitive[i < 3 ? 0 : i < 6 ? 1 : 2]++;
            n++;
            double residual = Math.max(Math.abs(a - g[i]), Math.abs(b - g[i]));
            worst = Math.max(worst, residual);
            if (!(residual < .005)) {
              if (misses++ < 12)
                System.out.printf(
                    Locale.ROOT,
                    "%s weight %.2f shift %.0f component %d FD %.6f %.6f g %.6f%n",
                    s,
                    weight,
                    move,
                    i,
                    a,
                    b,
                    g[i]);
            }
          }
        }
        System.out.printf(Locale.ROOT, "%s %.2f worst %.6f%n", s, weight, worst);
      }
    }
    if (emit) return;
    System.out.println(
        "misses="
            + misses
            + " unstable="
            + unstable
            + " slopes="
            + n
            + " nonfinite="
            + nonfinite
            + " sign flips rejected="
            + Arrays.toString(sensitive));
    if (misses != 0
        || unstable != 0
        || nonfinite != 0
        || Arrays.stream(sensitive).min().orElseThrow() == 0) throw new AssertionError();
  }
}
