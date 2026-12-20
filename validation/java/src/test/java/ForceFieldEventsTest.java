import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.AbstractForceField;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

class ForceFieldEventsTest {
  // E = x²/4, with exact steps from 4 to 2 to 0 in the pinned minimizer.
  private static class Quadratic extends AbstractForceField {
    Quadratic(StereoMolecule m, long interval) {
      super(m);
      mTimeInterval = interval;
    }

    @Override
    public double getTotalEnergy(double[] p) {
      return p[0] * p[0] / 4;
    }

    @Override
    public double getTotalEnergy() {
      return getTotalEnergy(mPos);
    }

    @Override
    public double updateGradient() {
      mGrad[0] = mPos[0] / 2;
      return 1;
    }

    @Override
    public double[] getCurrentPositions() {
      return mPos.clone();
    }
  }

  private static StereoMolecule model() {
    var m = new StereoMolecule();
    m.setAtomX(m.addAtom(2), 4);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  @Test
  void notificationsAndCommit() {
    for (long interval : new long[] {Long.MIN_VALUE, Long.MAX_VALUE}) {
      var m = model();
      var f = new Quadratic(m, interval);
      var intermediate = new ArrayList<Double>();
      var committed = new ArrayList<Double>();
      f.addListener(() -> intermediate.add(f.getCurrentPositions()[0]));
      f.addListener(() -> committed.add(m.getAtomX(0)));
      assertEquals(0, f.minimise());
      assertEquals(interval < 0 ? List.of(2.0, 0.0) : List.of(0.0), intermediate);
      assertEquals(interval < 0 ? List.of(4.0, 0.0) : List.of(0.0), committed);
      assertEquals(0, m.getAtomX(0));
    }
  }

  @Test
  void interruptLeavesMoleculeUntouched() {
    var m = model();
    var f = new Quadratic(m, Long.MIN_VALUE);
    var events = new ArrayList<Double>();
    f.addListener(
        () -> {
          events.add(f.getCurrentPositions()[0]);
          f.interrupt();
        });
    assertEquals(1, f.minimise());
    assertEquals(List.of(2.0, 2.0), events);
    assertEquals(4, m.getAtomX(0));
    var state = new double[3];
    f.getState(state);
    assertArrayEquals(new double[] {2, 0, 0}, state);
    state[0] = 3;
    f.setState(state);
    state[0] = -1;
    assertEquals(2.25, f.getTotalEnergy());
  }

  @Test
  void populationVariance() {
    var m = model();
    m.setAtomX(m.addAtom(2), 6);
    m.setAtomX(m.addAtom(2), 8);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var f = new Quadratic(m, Long.MAX_VALUE);
    assertEquals(8.0 / 3, f.coordVariance(0));
    assertEquals(0, f.coordVariance(1));
    assertEquals(0, f.coordVariance(2));
    assertEquals(0, new Quadratic(model(), 0).coordVariance(0));
  }
}
