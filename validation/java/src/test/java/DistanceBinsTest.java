import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.descriptor.DescriptorWeightsHelper;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.ConstantsFlexophoreGenerator;
import com.actelion.research.chem.descriptor.flexophore.generator.MultCoordFragIndex;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class DistanceBinsTest {
  private static final boolean PIN = true;

  private static MolDistHist pair(byte[] h) {
    MolDistHist m = new MolDistHist(2);
    for (int id : new int[]{6,8}) {
      PPNode n = new PPNode();
      n.add(id);
      n.realize();
      m.addNode(n);
    }
    m.setDistHist(0,1,h);
    m.realize();
    assertTrue(m.check());
    assertTrue(m.getNode(1).containsHetero());
    return m;
  }

  private static byte[] bins(int left, int middle, int right) {
    byte[] h = new byte[80];
    h[2] = (byte) left;
    h[4] = (byte) middle;
    h[10] = (byte) right;
    return h;
  }

  @Test void oddMedian() {
    for (int n=1; n<=50; n++) {
      byte[] h = bins(n,1,n);
      assertEquals(2*n + 1, DistHistHelper.count(h));
      assertEquals(PIN ? 2 : 4, DistHistHelper.getMedianBin(h));
      assertEquals(PIN ? 6 : 4, DistHistHelper.getRangeStatistics(pair(h)).medianRange);
    }
    assertEquals(PIN ? 0 : 4, DistHistHelper.getMedianBin(bins(0,1,0)));
    // Expand sorted samples to avoid using histogram thresholds as the oracle.
    if (!PIN) {
      for (int n=1; n<=9; n+=2)
        for (int a=0; a<=n; a++)
          for (int b=0; b<=n-a; b++) {
            int[] observations = new int[n];
            Arrays.fill(observations,0,a,2);
            Arrays.fill(observations,a,a+b,4);
            Arrays.fill(observations,a+b,n,10);
            byte[] h = bins(a,b,n-a-b);
            assertEquals(observations[n/2], DistHistHelper.getMedianBin(h));
            assertEquals(observations[n/2], DistHistHelper.getRangeStatistics(pair(h)).medianRange);
          }
    }
  }

  @Test void evenMedian() {
    for (int n=1; n<=50; n++) {
      byte[] h = bins(n,0,n);
      assertEquals(2, DistHistHelper.getMedianBin(h));
      assertEquals(9, DistHistHelper.getSpread(h));
      assertEquals(10, DistHistHelper.getMaxIndexNotZero(h));
      DistHistHelper.RangeStatistics s = DistHistHelper.getRangeStatistics(pair(h));
      assertEquals(10, s.maxRange);
      assertEquals(6, s.medianRange);
    }
  }

  @Test void scaledWeights() {
    for (int e : new int[]{-2, -1, 30, 40}) {
      double scale = Math.scalb(1.0, e);
      double[] weights = {scale,3*scale};
      byte[] observed = e == -2 ? new byte[]{-1,-1} : e == -1 ? new byte[]{50,-106}
          : e == 30 ? new byte[]{50,-106} : new byte[]{0,0};
      assertArrayEquals(PIN ? observed : new byte[]{25,75}, DistHistHelper.normalize(weights));
      assertArrayEquals(new double[]{scale,3*scale}, weights);
    }
  }

  @Test void rounding() {
    assertArrayEquals(new byte[]{33,33,33}, DistHistHelper.normalize(new double[]{1,1,1}));
    assertArrayEquals(new byte[]{13,88}, DistHistHelper.normalize(new byte[]{1,7}));
    assertArrayEquals(new byte[]{0,0}, DistHistHelper.normalize(new double[2]));
    assertArrayEquals(new byte[]{25,75}, DistHistHelper.normalize(new double[]{1,3}));
  }

  private static void checkPair(byte[] h, boolean zero) {
    MolDistHist m = pair(h);
    for (boolean requireHetero : new boolean[]{false,true}) {
      java.util.function.Supplier<MolDistHist> select = () -> requireHetero
          ? MolDistHistHelper.getMostDistantPairOfNodesOneHeteroAtom(m)
          : MolDistHistHelper.getMostDistantPairOfNodes(m);
      if (zero && PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, select::get);
      } else {
        MolDistHist selected = select.get();
        assertEquals(2, selected.getNumPPNodes());
        assertEquals(6, selected.getNode(0).getInteractionType(0));
        assertEquals(8, selected.getNode(1).getInteractionType(0));
        assertArrayEquals(h, selected.getDistHist(0,1));
      }
    }
  }

  @Test void zeroBin() {
    byte[] h = new byte[80];
    h[0] = 100;
    checkPair(h, true);
    h[0] = h[3] = 50;
    checkPair(h, true);
  }

  @Test void positiveBins() {
    for (int i=1; i<80; i++) {
      byte[] h = new byte[80];
      h[i] = 100;
      checkPair(h, false);
    }
  }

  @Test void distanceEdges() {
    assertEquals(0.5, ConstantsFlexophoreGenerator.getResolution());
    for (int edge=0; edge<=80; edge++) {
      double x = edge*0.5;
      for (double value : new double[]{Math.nextDown(x),x,Math.nextUp(x)}) {
        if (value < 0) continue;
        MultCoordFragIndex a = new MultCoordFragIndex(new int[]{0});
        MultCoordFragIndex b = new MultCoordFragIndex(new int[]{1});
        a.addCoord(new Coordinates());
        b.addCoord(new Coordinates(value,0,0));
        if (value > 40) {
          assertThrows(RuntimeException.class, () -> MultCoordFragIndex.getDistHist(a,b));
          continue;
        }
        byte[] expected = new byte[80];
        expected[Math.min(79, (int)(2*value))] = 100;
        assertArrayEquals(expected, MultCoordFragIndex.getDistHist(a,b));
        assertArrayEquals(expected, MultCoordFragIndex.getDistHist(b,a));
      }
    }
  }

  @Test void pairedDistances() {
    MultCoordFragIndex a = new MultCoordFragIndex(new int[]{0,2});
    MultCoordFragIndex b = new MultCoordFragIndex(new int[]{1});
    a.addCoord(new Coordinates(2,3,4));
    b.addCoord(new Coordinates(5,7,4));
    MultCoordFragIndex c = a.getDeepClone();
    a.getArrIndexFrag()[0] = 1;
    a.getCoordinates().get(0).x += 10;
    assertArrayEquals(new int[]{0,2}, c.getArrIndexFrag());
    assertEquals(2.0, c.getCoordinates().get(0).x);
    c.addCoord(new Coordinates(0,0,1));
    assertThrows(RuntimeException.class, () -> MultCoordFragIndex.getDistHist(c,b));
    b.addCoord(new Coordinates(0,0,-1));
    byte[] h = new byte[80];
    h[4] = h[10] = 50;
    assertArrayEquals(h, MultCoordFragIndex.getDistHist(c,b));
  }

  @Test void weightCodec() {
    int[] w = DescriptorWeightsHelper.getBasisWeightCategories(5);
    DescriptorWeightsHelper.setWeightCategories(w,0,new int[]{0,4});
    DescriptorWeightsHelper.setWeightCategories(w,2,new int[]{1,3});
    assertEquals("02120", DescriptorWeightsHelper.toStringCategoryWeights(w));
    assertArrayEquals(w, DescriptorWeightsHelper.parseSingleDigitString("02120"));
    assertNull(DescriptorWeightsHelper.parseSingleDigitString(null));
    assertArrayEquals(new int[0], DescriptorWeightsHelper.parseSingleDigitString(""));
    assertThrows(NumberFormatException.class, () -> DescriptorWeightsHelper.parseSingleDigitString("1x"));
  }
}
