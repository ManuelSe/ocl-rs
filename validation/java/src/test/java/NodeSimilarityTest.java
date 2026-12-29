import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore;
import com.actelion.research.chem.descriptor.flexophore.PPNode;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.PPNodeSimilarity;
import com.actelion.research.chem.interactions.statistics.InteractionDistanceStatistics;
import java.net.URL;
import java.net.URLClassLoader;
import java.util.*;
import org.junit.jupiter.api.Test;

public class NodeSimilarityTest {
  private static final boolean PIN = true;
  private static final int C = 390, N = 391, O = 392, F = 9, SP2_O = 264;
  private static final double EPS = 1e-11;

  private static PPNode node(int... types) {
    var n = new PPNode();
    for (int t : types) n.add(t);
    n.realize();
    return n;
  }

  // Independent profile construction from the lower-level fitted potentials.
  private record Well(long count, double position, double depth) {}
  private static Well well(int probe, int atom) {
    var potential = InteractionDistanceStatistics.getInstance().getFunction(probe,atom);
    if (potential==null) return new Well(0,4.5,0);
    double best = Double.POSITIVE_INFINITY;
    int location = 0;
    for (int tick=32;tick<=90;tick++) {
      double energy = potential.getSpline().value(tick/20.);
      if (best<0 && energy>best+.5) break;
      if (energy<best) {
        best=energy;
        location=tick;
      }
    }
    long sum = Arrays.stream(potential.getOccurencesArray()).asLongStream().sum();
    return new Well(sum,location/20.,best);
  }

  private static double pair(int a,int b) {
    long total = 0;
    double distance = 0;
    for (int probe : InteractionDistanceStatistics.getInstance().getAtomKeySet()) {
      var x = well(probe,a);
      var y = well(probe,b);
      long weight = x.count+y.count;
      total += weight;
      distance += weight*(Math.abs(x.position-y.position)/5.8+Math.min(2,Math.abs(x.depth-y.depth))/4);
    }
    assertTrue(total>0);
    return 1-distance/total;
  }

  private static double direct(PPNodeSimilarity s,int mode,PPNode a,PPNode b) {
    return switch(mode) {
      case 0 -> s.getSimilaritySimple(a,b);
      case 1 -> s.getSimilarityHardMatchMultiplicative(a,b);
      case 2 -> s.getSimilarityHardMatchAverage(a,b);
      case 3 -> s.getSimilarityHardMatchOptimistic(a,b);
      case 4 -> s.getSimilarityExtraCarbonConsideration(a,b);
      default -> throw new AssertionError();
    };
  }

  @Test
  void fiveModes() {
    double no = pair(N,O), co = pair(C,O);
    assertTrue(no>.91 && no<.94 && co<.89);
    var a = node(O);
    var b = node(N,C);
    String[] labels = {"simple","hard thresh multiplicative","hard thresh average",
                       "hard thresh optimistic","carbon"};
    double[] values = {co*no,no,0,no,no};
    for (int mode=0;mode<5;mode++) {
      var s = new PPNodeSimilarity(-1,mode);
      s.setVerbose(false);
      assertTrue(s.toStringParameter().contains(labels[mode]));
      assertTrue(s.isValidType(O));
      assertFalse(s.isValidType(0));
      var handler = new DescriptorHandlerFlexophore(-1,mode,.89,.15,false);
      for (var h : List.of(handler,handler.getThreadSafeCopy())) {
        var objective = h.getObjectiveCompleteGraph();
        assertEquals(values[mode],objective.getSimilarityNodes(a,b),EPS);
        assertEquals(values[mode],objective.getSimilarityNodes(b,a),EPS);
      }
      assertEquals(values[mode],direct(s,mode,a,b),EPS);
      assertEquals(values[mode],s.getSimilarity(b,a),EPS);
      assertEquals(1,s.getSimilarity(a,a));
      assertEquals(values[mode],s.getSimilarity(a,b),EPS);
    }
    var standard = new DescriptorHandlerFlexophore().getObjectiveCompleteGraph();
    assertEquals(no,standard.getSimilarityNodes(a,b),EPS);
  }

  @Test
  void thresholdAndPercentile() {
    var s = new PPNodeSimilarity(-1,1);
    var a = node(N);
    var b = node(O);
    double no = pair(N,O);
    for (double threshold : new double[]{.89,.94,1,.91}) {
      s.setThreshSimilarityHardMatch(threshold);
      assertTrue(s.toStringParameter().endsWith("threshold="+threshold));
      assertEquals(1,s.getSimilarity(a,a));
      double expected = threshold>no ? 0 : no;
      assertEquals(expected,s.getSimilarityHardMatchMultiplicative(a,b),EPS);
      assertEquals(expected,s.getSimilarityHardMatchAverage(b,a),EPS);
      assertEquals(no,s.getSimilarityHardMatchOptimistic(a,b),EPS);
    }
    var four = node(F,N,O,SP2_O);
    double fo=pair(F,O), oo=pair(SP2_O,O);
    assertTrue(fo<no && no<oo && oo<1);
    assertEquals((1+oo)/2,s.getSimilarityHardMatchOptimistic(b,four),EPS);
    s.setThreshSimilarityHardMatch(.89);
    assertEquals((fo+no+oo+1)/4,s.getSimilarityHardMatchAverage(b,four),EPS);
    assertEquals(fo*no*oo,s.getSimilarityHardMatchMultiplicative(four,b),EPS);
    assertEquals(List.of(1.),s.getSimilarityList(node(),node()));
    assertEquals(0,s.getSimilarity(node(),a));
  }

  @Test
  void tiedCardinalityAndCarbonFraction() {
    var s = new PPNodeSimilarity(-1,2);
    var a = node(C,N);
    var b = node(F,O);
    double nf = pair(N,F), no = pair(N,O);
    assertTrue(Math.max(pair(C,F),pair(C,O))<.89);
    assertTrue(Math.min(nf,no)>.89);
    for (boolean reverse : new boolean[]{true,false}) {
      var list = s.getSimilarityList(reverse ? b : a,reverse ? a : b);
      assertArrayEquals(new double[]{nf,no},list.stream().mapToDouble(Double::doubleValue).toArray(),EPS);
    }
    assertEquals(0,s.getSimilarityExtraCarbonConsideration(node(C,C,O,O),node(C)));
    assertEquals(1,s.getSimilarityExtraCarbonConsideration(node(C,C,C,O,O),node(C)));
    assertEquals(1,s.getSimilarityExtraCarbonConsideration(node(C),node(C,C,O)));
    assertEquals(0,s.getSimilarityExtraCarbonConsideration(node(C),node(O)));
  }

  // Invoked in a fresh loader so the serial cache cannot affect any other tests.
  public static double[] serial(int first,int second) {
    var a = PPNodeSimilarity.getInstance(-1,first);
    var b = PPNodeSimilarity.getInstance(-1,second);
    var again = PPNodeSimilarity.getInstance(-1,first);
    var c = node(C);
    var o = node(O);
    return new double[]{a.getSimilarity(c,o),b.getSimilarity(c,o),again.getSimilarity(c,o),
                        again==a ? 1 : 0, a==b ? 1 : 0};
  }

  private static URL source(Class<?> c) {
    return c.getProtectionDomain().getCodeSource().getLocation();
  }

  private static double[] isolated(int first,int second) throws Exception {
    URL[] urls = {source(NodeSimilarityTest.class),source(PPNodeSimilarity.class),source(PPNode.class)};
    try (var loader = new URLClassLoader(urls,ClassLoader.getPlatformClassLoader())) {
      return (double[])loader.loadClass(NodeSimilarityTest.class.getName())
          .getMethod("serial",int.class,int.class).invoke(null,first,second);
    }
  }

  @Test
  void reuseByModeAndSize() throws Exception {
    double co = pair(C,O);
    assertArrayEquals(new double[]{co,PIN ? co : 0,co,1,PIN ? 1 : 0},isolated(0,4),EPS);
    assertArrayEquals(new double[]{0,PIN ? 0 : co,0,1,PIN ? 1 : 0},isolated(4,0),EPS);
    int[] types = InteractionDistanceStatistics.getInstance().getAtomKeySet().stream()
        .mapToInt(Integer::intValue).filter(t -> (t & 127)!=6).sorted().toArray();
    assertTrue(types.length>21);
    var objective = new DescriptorHandlerFlexophore().getObjectiveCompleteGraph();
    for (int mode=0;mode<5;mode++) {
      var s = new PPNodeSimilarity(-1,mode);
      for (int t : types) assertTrue(s.isValidType(t));
      for (int width : new int[]{20,21,types.length,1}) {
        var n = node(Arrays.copyOf(types,width));
        assertEquals(width,n.getInteractionTypeCount());
        if (PIN && width>20) {
          if (mode==0 || mode==4)
            assertThrows(ArrayIndexOutOfBoundsException.class,() -> s.getSimilarity(n,n));
          else {
            var ex = assertThrows(RuntimeException.class,() -> s.getSimilarity(n,n));
            assertInstanceOf(ArrayIndexOutOfBoundsException.class,ex.getCause());
          }
        } else {
          assertEquals(1,s.getSimilarity(n,n));
          assertEquals(1,objective.getSimilarityNodes(n,n));
          assertEquals(s.getSimilarity(n,node(types[0])),s.getSimilarity(node(types[0]),n),EPS);
        }
      }
    }
  }
}
