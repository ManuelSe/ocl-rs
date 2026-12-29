import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.AbstractForceField;
import com.actelion.research.chem.forcefield.ForceFieldChangeListener;
import com.actelion.research.chem.forcefield.mmff.Sdf;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ProjectedMinimumTest {
  @TempDir Path tmp;
  // Independent isotropic restraints E = sum_i ||x_i - reference_i||² / 2.
  private static final class Restraints extends AbstractForceField {
    private final double[] reference;
    Restraints(StereoMolecule m, double[] target) {
      super(m);
      mTimeInterval = Long.MAX_VALUE;
      reference = target.clone();
    }

    public double getTotalEnergy(double[] x) {
      double energy = 0;
      for (int i = 0; i < x.length; i++) {
        double d = x[i] - reference[i];
        energy += d*d / 2;
      }
      return energy;
    }

    public double getTotalEnergy() {
      return getTotalEnergy(mPos);
    }

    public double updateGradient() {
      for (int i = 0; i < mGrad.length; i++) mGrad[i] = mPos[i] - reference[i];
      return 1;
    }

    public double[] getCurrentPositions() {
      return mPos.clone();
    }

    double[] gradient() {
      return mGrad.clone();
    }
  }

  private static final double[] START = {3,-4,5, -2,6,8, 11,1,-7, 7,4,6};
  private static final double[] TARGET = {1,2,3, -3,-4,-5, 5,-2,1, 4,8,7};

  private static StereoMolecule cloud() {
    var m = new StereoMolecule();
    for (int i = 0; i < 4; i++) {
      m.addAtom(2);
      m.setAtomX(i, START[3*i]);
      m.setAtomY(i, START[3*i+1]);
      m.setAtomZ(i, START[3*i+2]);
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  private static double[] coordinates(StereoMolecule m) {
    double[] x = new double[12];
    for (int i = 0; i < 4; i++) {
      x[3*i] = m.getAtomX(i);
      x[3*i+1] = m.getAtomY(i);
      x[3*i+2] = m.getAtomZ(i);
    }
    return x;
  }

  private static int[] select(int mask) {
    var atoms = new ArrayList<Integer>();
    for (int i = 3; i >= 0; i--) if ((mask & (1<<i)) != 0) atoms.add(i);
    return atoms.stream().mapToInt(Integer::intValue).toArray();
  }

  @Test
  void projectedFiniteDifferences() {
    var f = new Restraints(cloud(), TARGET);
    double[] expected = new double[12];
    for (int i = 0; i < 12; i++) {
      var x = START.clone();
      x[i] += 0.125;
      double plus = f.getTotalEnergy(x);
      x[i] -= 0.25;
      expected[i] = (plus - f.getTotalEnergy(x)) * 4;
      assertEquals(START[i] - TARGET[i], expected[i]);
      assertNotEquals(0.0, expected[i]);
    }
    for (int mask = 0; mask < 16; mask++) {
      f.setFixedAtoms(select(mask));
      f.updateGradient();
      assertArrayEquals(expected, f.gradient());
      f.zeroGradient();
      double[] projected = expected.clone();
      for (int i = 0; i < 12; i++) if ((mask & (1 << (i/3))) != 0) projected[i] = 0;
      assertArrayEquals(projected, f.gradient());
      f.zeroGradient();
      assertArrayEquals(projected, f.gradient());
      assertArrayEquals(START, f.getCurrentPositions());
    }
    f.setFixedAtoms(null);
    f.updateGradient();
    f.zeroGradient();
    assertArrayEquals(expected, f.gradient());
  }

  @Test
  void committedPositionsAndCallbacks() {
    for (int mask = 0; mask < 15; mask++) {
      var m = cloud();
      var f = new Restraints(m, TARGET);
      f.setFixedAtoms(select(mask));
      double[] expected = TARGET.clone();
      for (int i : select(mask)) System.arraycopy(START, 3*i, expected, 3*i, 3);
      List<double[]> snapshots = new ArrayList<>();
      ForceFieldChangeListener listener = () -> snapshots.add(coordinates(m));
      listener.stateChanged();
      f.addListener(listener);
      assertEquals(0, f.minimise(5, 1e-8, 1e-10));
      assertEquals(2, snapshots.size());
      assertArrayEquals(START, snapshots.getFirst());
      assertArrayEquals(expected, snapshots.getLast());
      assertArrayEquals(expected, f.getCurrentPositions());
      assertEquals(f.getTotalEnergy(expected), f.getTotalEnergy());
    }
  }

  @Test
  void sdfRestraintReference() throws Exception {
    var text = new StringBuilder("cloud\n  example\n\n  4  0  0  0  0  0  0  0  0  0999 V2000\n");
    for (int i = 0; i < 4; i++) {
      text.append(String.format(Locale.ROOT, "%10.4f%10.4f%10.4f He  0  0  0  0  0  0  0  0  0  0  0  0%n",
          TARGET[3*i], TARGET[3*i+1], TARGET[3*i+2]));
    }
    var file = Files.writeString(tmp.resolve("target.sdf"), text + "M  END\n$$$$\n");
    var changed = Files.writeString(tmp.resolve("other.sdf"),
        Files.readString(file).replaceFirst("1[.]0000", "9.0000"));
    Sdf.OnMolecule matchesMinimum = (input, reference) -> {
      var v = Sdf.getPositions(input);
      double[] target = new double[12];
      for (int i = 0; i < 4; i++) {
        target[3*i] = v[i].x;
        target[3*i+1] = v[i].y;
        target[3*i+2] = v[i].z;
      }
      var f = new Restraints(cloud(), target);
      return f.minimise() == 0 && Arrays.equals(f.getCurrentPositions(), TARGET);
    };
    assertTrue(matchesMinimum.check(file.toString(), null));
    assertFalse(matchesMinimum.check(changed.toString(), null));
  }
}
