import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesaflex.MetropolisMonteCarloHelper;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class TorsionRelevanceTest {
  // rotation-006
  private static final boolean PIN = true;
  private static final String[] ORDERS = {"C+-", "C-+", "+-C", "-+C", "+C-", "-C+"};
  private static final int[] DIRECTIONS = {0, 2, 8, 31};
  private static final double[][] XYZ = {
    {-.6, 1, 0},
    {0, 0, 0},
    {1.5, 0, 0},
    {2, 1, 0},
    {3.5, 1, .2},
    {4, 2, -.3},
    {8, 2, 1},
    {-4, 1, -1}
  };

  private static class Sample {
    final StereoMolecule m = new StereoMolecule();
    final int[] at = new int[8];

    Sample(String order, int flip, boolean explicit) {
      for (char part : order.toCharArray()) {
        if (part == 'C') for (int i = 0; i < 6; i++) site(i, 6, 0);
        else if (part == '+') site(6, 11, 1);
        else site(7, 17, -1);
      }
      for (int b = 0; b < 5; b++) {
        boolean reverse = (flip & (1 << b)) != 0;
        m.addBond(at[reverse ? b + 1 : b], at[reverse ? b : b + 1], 1);
      }
      if (explicit) ConformerGenerator.addHydrogenAtoms(m);
      m.ensureHelperArrays(Molecule.cHelperCIP);
    }

    void site(int i, int element, int charge) {
      at[i] = m.addAtom(element);
      m.setAtomCharge(at[i], charge);
      m.setAtomMapNo(at[i], i + 1, false);
      m.getAtomCoordinates(at[i]).set(XYZ[i][0], XYZ[i][1], XYZ[i][2]);
    }

    Coordinates point(int i) {
      return m.getAtomCoordinates(at[i]);
    }

    // Signed dihedral in carbon order, independently of the stored endpoints.
    double phase(int b) {
      Coordinates axis = point(b + 1).subC(point(b)).unitC();
      Coordinates u = axis.cross(point(b - 1).subC(point(b)));
      Coordinates v = axis.cross(point(b + 2).subC(point(b + 1)));
      return atan2(axis.dot(v.cross(u)), u.dot(v));
    }
  }

  private static float[] weights(int flip) {
    // The internal cuts split six carbons into 2+4, 3+3 and 4+2. Neither ion is attached.
    if (!PIN) return new float[] {.125f, .5f, .75f, .5f, .125f};
    // Recorded endpoint dependence with both ions present.
    return new float[] {.125f, (flip & 2) == 0 ? 1f : .5f, .75f, (flip & 8) == 0 ? .5f : 1f, .125f};
  }

  @Test
  void spectatorPermutations() {
    for (String order : ORDERS)
      for (int flip = 0; flip < 32; flip++)
        for (boolean explicit : new boolean[] {false, true}) {
          Sample s = new Sample(order, flip, explicit);
          StereoMolecule m = s.m;
          assertEquals(8, m.getAtoms());
          assertEquals(explicit ? 22 : 8, m.getAllAtoms());
          float[] w = weights(flip);
          assertArrayEquals(w, TorsionRelevanceHelper.getRelevance(m, (boolean[]) null));
          assertArrayEquals(
              new float[] {0, w[1], w[2], w[3], 0},
              TorsionRelevanceHelper.getRelevance(
                  m, new boolean[] {false, true, true, true, false}));
          assertArrayEquals(
              new float[] {w[3], w[1], w[3], w[2]},
              TorsionRelevanceHelper.getRelevance(m, new int[] {3, 1, 3, 2}));
          float[] inner = {w[1], w[2], w[3]};
          assertArrayEquals(
              inner, TorsionDescriptor.getRotatableBondWeights(m, new int[] {1, 2, 3}));
          assertArrayEquals(inner, new TorsionDescriptorHelper(m, true).getBondRelevances());
          for (int i = 0; i < 8; i++) {
            assertEquals(i + 1, m.getAtomMapNo(s.at[i]));
            assertEquals(i < 6 ? 6 : i == 6 ? 11 : 17, m.getAtomicNo(s.at[i]));
            assertEquals(i < 6 ? 0 : i == 6 ? 1 : -1, m.getAtomCharge(s.at[i]));
          }
        }
  }

  @Test
  void descriptorBoundary() {
    for (String order : ORDERS)
      for (int flip : DIRECTIONS)
        for (boolean weighted : new boolean[] {false, true}) {
          Sample s = new Sample(order, flip, false);
          TorsionDescriptorHelper helper = new TorsionDescriptorHelper(s.m, weighted);
          float[] w = weights(flip);
          double first = weighted ? w[1] : 1;
          double total = weighted ? w[1] + w[2] + w[3] : 3;
          for (double degrees : new double[] {7.49, 7.51, 10, 14.99, 15.01})
            for (int sign : new int[] {1, -1}) {
              Conformer a = new Conformer(s.m), b = new Conformer(a);
              // C1-C2 lies on x. This move changes only the first torsion.
              double radians = sign * toRadians(degrees);
              b.getCoordinates(s.at[0]).set(-.6, cos(radians), sin(radians));
              TorsionDescriptor x = helper.getTorsionDescriptor(a),
                  y = helper.getTorsionDescriptor(b);
              boolean equal = degrees * first <= (weighted ? 7.5 : 15);
              assertEquals(equal, x.equals(y));
              assertEquals(equal, y.equals(x));
              assertEquals(degrees * first / (180 * total), x.getDissimilarity(y), 2e-7);
              assertEquals(x.getDissimilarity(y), y.getDissimilarity(x));
              ConformerSet set = new ConformerSet(helper);
              assertTrue(set.add(a));
              assertEquals(!equal, set.add(b));
              assertEquals(equal ? 1 : 2, set.size());
            }
        }
  }

  @Test
  void proposalAngles() {
    for (String order : ORDERS)
      for (int flip : DIRECTIONS) {
        Sample s = new Sample(order, flip, false);
        var mc = new MetropolisMonteCarloHelper(s.m);
        assertTrue(mc.init());
        var random = new Random(1234);
        float[] w = weights(flip);
        double maxWeight = max(w[1], max(w[2], w[3]));
        double[] start = {0, s.phase(1), s.phase(2), s.phase(3)};
        for (int i = 0; i < 16; i++) {
          int sign = random.nextInt(2) == 0 ? -1 : 1;
          int chosen = 1 + random.nextInt(3);
          // Masked terminal bonds set the lower weight to zero.
          double angle = sign * toRadians(60 - 55 * w[chosen] / maxWeight);
          mc.step();
          for (int b = 1; b <= 3; b++)
            assertEquals(
                b == chosen ? angle : 0, IEEEremainder(s.phase(b) - start[b], 2 * PI), 2e-12);
          for (int j = 6; j < 8; j++)
            assertArrayEquals(XYZ[j], new double[] {s.point(j).x, s.point(j).y, s.point(j).z}, 0);
          mc.undoStep();
          for (int j = 0; j < 8; j++)
            assertArrayEquals(
                XYZ[j], new double[] {s.point(j).x, s.point(j).y, s.point(j).z}, 2e-12);
        }
      }
  }

  @Test
  void connectedControls() {
    // Connected hexane only, as required by the molecular flexibility API.
    var calculator = new MolecularFlexibilityCalculator();
    // COD gaps 80, 80, 96 degrees and minor-to-major frequency ratio 9/91.
    double ratio = 9. / 91;
    double empty = 96 + 120 * (1 - pow(ratio, .3)) + 120 * (1 - sqrt(ratio));
    double raw = 14. / 16 * (1 + cos(toRadians(empty / 2))) / 2;
    double expected = 1 - pow(1 - pow(raw, .7), 1 / .7);
    for (int flip = 0; flip < 32; flip++) {
      var m = new Sample("C", flip, false).m;
      assertArrayEquals(
          new float[] {1f / 6, 4f / 6, 1, 4f / 6, 1f / 6},
          TorsionRelevanceHelper.getRelevance(m, (boolean[]) null));
      assertEquals(expected, calculator.calculateMolecularFlexibility(m), 2e-7);
    }
  }

  @Test
  void ringAndBalancedCut() {
    for (String smiles : new String[] {"CCCC.C1CCCCC1", "C1CCCCC1.CCCC"}) {
      var m = new SmilesParser().parseMolecule(smiles);
      float[] all = TorsionRelevanceHelper.getRelevance(m, (boolean[]) null);
      assertEquals(9, all.length);
      int offset = smiles.startsWith("CCCC.") ? 0 : 6;
      for (int b = 0; b < 9; b++)
        assertEquals(b == offset + 1 ? .4f : b == offset || b == offset + 2 ? .1f : .33f, all[b]);
    }
  }
}
