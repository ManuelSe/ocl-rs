import static org.junit.jupiter.api.Assertions.*;
import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.conf.BondRotationHelper;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesaflex.*;
import com.actelion.research.chem.optimization.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexibleSearchAuditTest {
  // All carbon angles tetrahedral. Even carbons continue along +x.
  private static StereoMolecule alcohol(int n) {
    var m = new SmilesParser().parseMolecule("O" + "C".repeat(n));
    double a = Math.sqrt(8.0)/3;
    m.getAtomCoordinates(0).set(0,0,0);
    m.getAtomCoordinates(1).set(1.43,0,0);
    for (int i = 2; i <= n; i++) {
      var dir = i%2 == 0 ? new Coordinates(1.0/3,a,0) : new Coordinates(1,0,0);
      m.getAtomCoordinates(i).set(m.getAtomCoordinates(i-1).addC(dir.scaleC(1.53)));
    }
    hydrogen(m, 0, new Coordinates(-0.32,-0.9,0.1));
    for (int i = 1; i <= n; i++) {
      int s = i%2 == 0 ? -1 : 1;
      for (int z : new int[]{-1,1})
        hydrogen(m, i, new Coordinates(s/3.0, -s*a/2, z*Math.sqrt(2.0/3)).scale(1.09));
      if (i == n) hydrogen(m, i, (s < 0 ? new Coordinates(1,0,0) : new Coordinates(1.0/3,a,0)).scale(1.09));
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(3*n+3, m.getAllAtoms());
    return m;
  }

  private static void hydrogen(StereoMolecule m, int center, Coordinates offset) {
    int h = m.addAtom(1);
    m.addBond(center,h,Molecule.cBondTypeSingle);
    m.getAtomCoordinates(h).set(m.getAtomCoordinates(center).addC(offset));
  }

  private record Start(StereoMolecule ref, BondRotationHelper helper,
                       EvaluableFlexibleOverlap eval, PheSASetting settings) {}

  private static Start start(int n, int m, double weight) {
    var ref = alcohol(n);
    var fit = alcohol(m);
    var shape = new PheSAAlignment(ref,fit);
    var align = new FlexibleShapeAlignment(ref,fit);
    var settings = align.getSettings();
    settings.setPpWeight(weight);
    double baseline = align.calcMin(fit);
    assertTrue(Double.isFinite(baseline));
    align.restrainedRelaxation(fit,baseline);
    boolean[] hydrogens = new boolean[fit.getAllAtoms()];
    for (int i = 0; i < hydrogens.length; i++) hydrogens[i] = fit.getAtomicNo(i) == 1;
    var helper = new BondRotationHelper(fit,true);
    var eval = new EvaluableFlexibleOverlap(shape,ref,new Conformer(fit),helper,settings,
        hydrogens,new HashMap<>(Map.of("dielectric constant",4.0)));
    eval.setState(eval.getState());
    eval.setE0(baseline);
    return new Start(ref,helper,eval,settings);
  }

  // Integrate each pair of unweighted Gaussian densities by completing the square.
  private static double alpha(int z) {
    double r = switch(z) {
      case 6 -> 1.77f;
      case 8 -> 1.50f;
      default -> throw new IllegalArgumentException();
    };
    return 2.41798793102 / (r*r);
  }

  private static double overlap(StereoMolecule a, StereoMolecule b) {
    double sum = 0;
    for (int i = 0; i < a.getAllAtoms(); i++)
      for (int j = 0; j < b.getAllAtoms(); j++) {
        if (a.getAtomicNo(i) == 1 || b.getAtomicNo(j) == 1) continue;
        double x = alpha(a.getAtomicNo(i)), y = alpha(b.getAtomicNo(j));
        double d = a.getAtomCoordinates(i).distance(b.getAtomCoordinates(j));
        if (d < 3.2)
          sum += 8*Math.pow(Math.PI/(x+y), 1.5)*Math.exp(-x*y*d*d/(x+y));
      }
    return sum;
  }

  private static double score(Start s) {
    var a = s.ref;
    var b = s.eval.getFitConf().toMolecule(null);
    double ab = overlap(a,b);
    return Math.min(1,ab/(overlap(a,a)+overlap(b,b)-ab));
  }

  private static double[] replay(int n, boolean useTranslation) {
    var s = start(n,n,0);
    var eval = s.eval;
    double[] current = new OptimizerLBFGS(200,0.001).optimize(eval);
    assertArrayEquals(current,eval.getState());
    double initial = score(s);
    assertTrue(initial > 0.99);
    assertTrue(current[0] < 0);
    double old = useTranslation ? current[0] : initial;
    var random = new Random(12345L);
    var helper = new MCHelper(s.helper,null,random);
    for (int i = 0; i < 50; i++) {
      var proposal = current.clone();
      helper.torsionPerturbation(eval.getFitConf(),proposal);
      eval.setState(proposal);
      new OptimizerLBFGS(200,0.001).optimize(eval);
      double next = score(s);
      boolean accept = next > old || random.nextDouble() < Math.exp((next-old)/0.0043);
      if (i == 0) {
        assertTrue(next < initial - 0.04);
        assertEquals(useTranslation,accept);
      }
      if (accept) {
        current = eval.getState();
        old = next;
      } else eval.setState(current);
    }
    return eval.getCartState();
  }

  private static double[] delivered(int n) {
    var fit = alcohol(n);
    var alignment = new FlexibleShapeAlignment(alcohol(n),fit);
    alignment.getSettings().setPpWeight(0);
    var result = alignment.align();
    assertTrue(Double.isFinite(result[0]));
    double[] v = new double[3*fit.getAllAtoms()];
    for (int i = 0; i < fit.getAllAtoms(); i++) {
      v[3*i] = fit.getAtomX(i);
      v[3*i+1] = fit.getAtomY(i);
      v[3*i+2] = fit.getAtomZ(i);
    }
    return v;
  }

  @Test
  void initialScoreDiscrepancy() {
    for (int n : new int[]{3,5}) {
      var observed = delivered(n);
      var wrong = replay(n,true);
      var expected = replay(n,false);
      assertTrue(java.util.stream.IntStream.range(0,wrong.length)
          .anyMatch(i -> Math.abs(wrong[i]-expected[i]) > 0.5));
      assertArrayEquals(wrong,observed,1e-9);
    }
  }

  @Test
  void metropolisControl() {
    var s = start(3,3,0);
    var eval = s.eval;
    var state = new OptimizerLBFGS(200,0.001).optimize(eval);
    assertArrayEquals(eval.getState(),state);
    var original = eval.getCartState();
    state[0] += 0.5;
    eval.setState(state);
    var moved = eval.getCartState();
    for (int i = 0; i < original.length; i++)
      assertEquals(i%3 == 0 ? 0.5 : 0,moved[i]-original[i],1e-10);
    var random = new Random(12345L);
    var mc = new MCHelper(s.helper,null,random);
    assertTrue(mc.accept(0.95,1.0));
    assertFalse(mc.accept(1.0,0.95));
    assertTrue(mc.accept(1.0,1.0));
    assertTrue(mc.accept(-0.01,0.95));
  }

  private static double[] evaluate(EvaluableFlexibleOverlap eval) {
    var gradient = new double[eval.getState().length];
    double value = eval.getFGValue(gradient);
    assertTrue(Double.isFinite(value));
    assertTrue(Arrays.stream(gradient).allMatch(Double::isFinite));
    var result = Arrays.copyOf(gradient,gradient.length+1);
    result[gradient.length] = value;
    return result;
  }

  private static EvaluableFlexibleOverlap displaced() {
    var source = start(4,4,0.25).eval;
    var v = source.getState();
    assertTrue(v.length > 6);
    v[0] = 0.35;
    v[5] = 0.15;
    v[6] += 0.12;
    source.setState(v);
    return source;
  }

  @Test
  void independentStateControl() {
    var first = displaced();
    var second = displaced();
    var original = evaluate(first);
    assertArrayEquals(original,evaluate(second),1e-10);
    var v = second.getState();
    v[1] += 0.8;
    second.setState(v);
    var moved = evaluate(second);
    assertNotEquals(original[v.length],moved[v.length],1e-5);
    assertArrayEquals(original,evaluate(first),1e-10);
    second.setState(first.getState());
    assertArrayEquals(original,evaluate(second),1e-10);
  }

  @Test
  void evaluatorCopyDiscrepancy() {
    var source = displaced();
    // Activate the strain branch to make loss of the energy baseline observable.
    source.setE0(-30);
    var before = evaluate(source);
    assertTrue(before[before.length-1] > 0);
    var coordinates = source.getCartState();
    assertThrows(NullPointerException.class,source::clone);
    assertThrows(NullPointerException.class,() -> new EvaluableFlexibleOverlap(source));
    assertArrayEquals(coordinates,source.getCartState());
    assertArrayEquals(before,evaluate(source),1e-10);
  }
}
