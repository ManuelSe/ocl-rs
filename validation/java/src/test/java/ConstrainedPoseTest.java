import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.AbstractScoringEngine;
import java.util.*;
import org.junit.jupiter.api.Test;

class ConstrainedPoseTest {
  private static final double EPS = 1e-10;
  private static final int SITES = 21;

  // No scoring or optimization may intervene between proposals.
  private static final class Moves extends AbstractScoringEngine {
    Moves(StereoMolecule m) {
      super(m, Set.of(), null);
    }

    public void init(LigandPose p, double e0) { candidatePose = p; }
    public void updateState() { throw new AssertionError(); }
    public double getScore() { throw new AssertionError(); }
    public double getFGValue(double[] gradient) { throw new AssertionError(); }
    public Map<String, Double> getContributions() { throw new AssertionError(); }
  }

  private record V(double x, double y, double z) {
    V plus(V b) { return new V(x + b.x, y + b.y, z + b.z); }
    V minus(V b) { return plus(b.times(-1)); }
    V times(double k) { return new V(x * k, y * k, z * k); }
    double dot(V b) { return x * b.x + y * b.y + z * b.z; }
    V cross(V b) { return new V(y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x); }
    V unit() { return times(1 / Math.sqrt(dot(this))); }

    V turn(V axis, double angle) {
      V axial = axis.times(dot(axis));
      return axial.plus(minus(axial).times(Math.cos(angle))).plus(axis.cross(this).times(Math.sin(angle)));
    }
  }

  // Explicit 1-hexanol. Labels 0 through 5 are carbons and 6 is oxygen.
  // A cut at j separates labels <= j from those > j, including attached H.
  private static final class Chain {
    final StereoMolecule mol = new StereoMolecule();
    final V[] xyz = new V[SITES];
    final int[] label = new int[SITES];
    final int[] heavy = new int[7];
    final int[] bond = new int[6];
    final int[] rotor;

    int atom(int site, int element, V point) {
      int i = mol.addAtom(element);
      label[i] = site;
      xyz[i] = point;
      mol.getAtomCoordinates(i).set(point.x, point.y, point.z);
      return i;
    }

    void hydrogen(int site, V offset) {
      int h = atom(site, 1, xyz[heavy[site]].plus(offset));
      mol.addBond(heavy[site], h, Molecule.cBondTypeSingle);
    }

    Chain(boolean permute) {
      for (int i = 0; i < 7; i++) {
        int j = permute ? 6-i : i;
        heavy[j] = atom(j, j == 6 ? 8 : 6, new V(j * 1.23, .44 * (j % 2 == 0 ? 1 : -1), 0));
      }
      int[] order = permute ? new int[]{5, 2, 0, 4, 1, 3} : new int[]{0, 1, 2, 3, 4, 5};
      for (int j : order)
        bond[j] = mol.addBond(heavy[permute ? j+1 : j], heavy[permute ? j : j+1], Molecule.cBondTypeSingle);
      rotor = Arrays.stream(order).filter(j -> j != 0).toArray();
      hydrogen(0, new V(-.89, -.63, 0));
      for (int i = 0; i < 6; i++)
        for (int sign : new int[]{-1, 1})
          hydrogen(i, new V(0, i % 2 == 0 ? .63 : -.63, sign * .89));
      hydrogen(6, new V(0, .55, .79));
      mol.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(7, mol.getAtoms());
      assertEquals(SITES, mol.getAllAtoms());
      for (int i = 0; i < SITES; i++) assertEquals(0, mol.getImplicitHydrogens(i));
    }

    double torsion(int j) {
      V a = xyz[heavy[j]], b = xyz[heavy[j+1]], axis = b.minus(a).unit();
      V left = xyz[heavy[j-1]].minus(a);
      V right = xyz[j == 5 ? SITES-1 : heavy[j+2]].minus(b);
      V p = left.minus(axis.times(left.dot(axis)));
      V q = right.minus(axis.times(right.dot(axis)));
      return Math.atan2(axis.dot(q.cross(p)), q.dot(p));
    }

    // Right-handed quarter-turn around the original all-site mean, then a translation.
    V[] frame(boolean turned) {
      if (!turned) return xyz.clone();
      V mean = Arrays.stream(xyz).reduce(V::plus).orElseThrow().times(1.0/SITES);
      V shift = mean.plus(new V(.75, -1.5, .25));
      V[] expected = new V[SITES];
      for (int i = 0; i < SITES; i++) {
        V d = xyz[i].minus(mean);
        expected[i] = shift.plus(new V(-d.y, d.x, d.z));
      }
      return expected;
    }

    void rotate(V[] positions, int j, double angle) {
      boolean prefix = j <= 2;
      int centre = prefix ? j : j+1;
      V pivot = positions[heavy[centre]];
      V axis = positions[heavy[prefix ? j+1 : j]].minus(pivot).unit();
      for (int i = 0; i < SITES; i++)
        if ((label[i] <= j) == prefix)
          positions[i] = pivot.plus(positions[i].minus(pivot).turn(axis, angle));
    }
  }

  private static double[] flat(V[] coords) {
    double[] result = new double[3*SITES];
    for (int i = 0; i < SITES; i++) {
      result[3*i] = coords[i].x;
      result[3*i+1] = coords[i].y;
      result[3*i+2] = coords[i].z;
    }
    return result;
  }

  private static void trajectory(boolean permute, boolean turned, boolean rollback) {
    Chain c = new Chain(permute);
    LigandPose pose = new LigandPose(new Conformer(c.mol), new Moves(c.mol), 0);
    assertEquals(12345L, LigandPose.SEED);
    Random rng = new Random(12345L);
    double[] start = new double[11];
    if (turned) {
      start[0] = .75;
      start[1] = -1.5;
      start[2] = .25;
      start[5] = Math.PI / 2;
    }
    for (int k = 0; k < 5; k++) start[k+6] = c.torsion(c.rotor[k]);
    assertEquals(start.length, pose.getState().length);
    for (int k = 6; k < start.length; k++)
      assertEquals(0, Math.IEEEremainder(pose.getState()[k] - start[k], 2*Math.PI), EPS);

    for (int mask = 0; mask < 32; mask++) {
      double[] expected = start.clone();
      V[] xyz = c.frame(turned);
      pose.setState(start.clone());
      assertArrayEquals(flat(xyz), pose.getCartState(), EPS);
      var locks = new ArrayList<Integer>();
      locks.add(c.bond[0]); // the methyl bond is never a rotor
      var free = new ArrayList<Integer>();
      for (int k = 0; k < 5; k++) {
        int j = c.rotor[k];
        if ((mask & (1 << (j-1))) == 0) locks.add(c.bond[j]);
        else free.add(k);
      }
      Collections.reverse(locks);
      pose.setMCSBondConstraints(locks);
      int seen = 0;
      for (int step = 0; step < 32; step++) {
        boolean reject = rollback && step % 4 == 3 && !free.isEmpty();
        double[] saved = reject ? pose.getState() : null;
        double[] prior = reject ? expected.clone() : null;
        V[] before = reject ? xyz.clone() : null;
        if (!free.isEmpty()) {
          double delta = rng.nextDouble() * Math.PI;
          if (!rng.nextBoolean()) delta = -delta;
          int slot = free.get(rng.nextInt(free.size()));
          seen |= 1 << (c.rotor[slot]-1);
          expected[slot+6] += delta;
          c.rotate(xyz, c.rotor[slot], delta);
        }
        pose.randomPerturbation();
        double[] actual = pose.getState();
        for (int i = 0; i < 6; i++) assertEquals(expected[i], actual[i]);
        for (int i = 6; i < 11; i++) {
          double error = Math.IEEEremainder(actual[i] - expected[i], 2*Math.PI);
          assertEquals(0, error, EPS);
        }
        double[] forecast = flat(xyz);
        assertArrayEquals(forecast, pose.getCartState(), EPS);
        if (reject) {
          // As in mcSearch, restore a prior pose without rewinding its random stream.
          pose.setState(saved.clone());
          assertArrayEquals(saved, pose.getState(), EPS);
          xyz = before;
          expected = prior;
          assertArrayEquals(flat(before), pose.getCartState(), EPS);
        }
      }
      assertEquals(mask, seen);
    }
  }

  @Test
  void nestedRotors() {
    trajectory(false, false, false);
    trajectory(false, true, false);
  }

  @Test
  void mixedOrder() {
    trajectory(true, false, false);
    trajectory(true, true, false);
  }

  @Test
  void rejectedMoves() {
    trajectory(true, true, true);
  }
}
