import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.statistics.*;
import com.actelion.research.util.datamodel.DoubleArray;
import com.actelion.research.util.datamodel.IntArray;
import java.util.*;
import org.junit.jupiter.api.Test;

class SummaryStatisticsTest {
  private static final boolean PIN = true;

  private static StatisticsOverview stats(double... values) {
    var s = new StatisticsOverview();
    s.add(values);
    return s;
  }

  private static double count(Matrix h) {
    double n = 0;
    for (int j=0; j<h.cols(); j++) n += h.get(2,j);
    return n;
  }

  @Test void positive() {
    var s = new StatisticsOverview();
    assertEquals("",s.toString());
    s.setName("sample");
    s.setBins(3);
    s.add(3.0);
    s.add(new int[]{1,2});
    s.add(new double[]{4,5});
    var model = s.evaluate();
    assertEquals("sample",s.getName());
    assertEquals(5,s.getNumData());
    assertEquals(3,s.getMean());
    assertEquals(Math.sqrt(2.5),s.getSdv(),1e-14);
    assertEquals(1,s.getMinAsInt());
    assertEquals(5,s.getMaxAsInt());
    assertEquals(3,s.getMedianAsInt());
    assertEquals(1,s.getPercentile05());
    assertEquals(5,s.getPercentile95());
    assertEquals(3,s.getHistogram().cols());
    assertEquals(5,count(s.getHistogram()));
    assertTrue(model.areAllFinite());
    assertEquals(1,model.min);
    assertEquals(3,model.avr);
    assertEquals(5,model.max);
    assertEquals(s.getSdv(),model.sdv);
    assertTrue(s.toString().contains("Values\t5"));
  }

  @Test void signedBounds() {
    var s = stats(-9,-2,-2,-1);
    s.evaluate();
    assertEquals(PIN ? 1 : 0,s.getValsBelowHistMin());
    assertEquals(PIN ? 1 : 0,s.getValsAboveHistMax());
    assertEquals(PIN ? 3 : 4,count(s.getHistogram()));
    var equal = stats(-2,-2);
    assertEquals(-2,equal.evaluate().avr);
    assertEquals(PIN ? 0 : 2,count(equal.getHistogram()));
  }

  @Test void tinyValues() {
    var tiny = stats(1e-12,2e-12,3e-12);
    var model = tiny.evaluate();
    assertEquals(PIN ? 0 : 2e-12,model.avr,1e-26);
    assertEquals(PIN ? 0 : 1e-12,model.sdv,1e-26);
    assertEquals(PIN ? 0 : 2e-12,tiny.getMedian());
    var zero = stats(0,0);
    assertEquals(0,zero.evaluate().sdv);
    if (PIN) {
      assertNull(zero.getHistogram());
      assertThrows(NullPointerException.class,zero::toString);
    } else {
      assertEquals(2,count(zero.getHistogram()));
      assertTrue(zero.toString().contains("Values\t2"));
    }
    assertThrows(RuntimeException.class,() -> zero.evaluate(0,0));
  }

  @Test void explicitBounds() {
    var s = stats(-3,1,2,3,5);
    s.setBins(2);
    s.evaluate(0,4);
    assertEquals(1,s.getValsBelowHistMin());
    assertEquals(1,s.getValsAboveHistMax());
    assertEquals(3,count(s.getHistogram()));
    assertEquals(1.6,s.getMean());
    assertEquals(-3,s.getMin());
    assertEquals(5,s.getMax());
  }

  @Test void counters() {
    for (boolean discrete : new boolean[]{false,true}) {
      var s = stats(-3,1,2,3,7);
      s.setBins(2);
      for (int i=0; i<2; i++) {
        if (discrete) s.evaluateIntegerBins(0,4);
        else s.evaluate(0,4);
        assertEquals(PIN ? i+1 : 1,s.getValsBelowHistMin());
        assertEquals(PIN ? i+1 : 1,s.getValsAboveHistMax());
      }
      if (discrete) s.evaluate(-5,9);
      else s.evaluateIntegerBins(-5,9);
      assertEquals(PIN ? 2 : 0,s.getValsBelowHistMin());
      assertEquals(PIN ? 2 : 0,s.getValsAboveHistMax());
    }
  }

  @Test void integerExtremes() {
    var s = new StatisticsOverview(new IntArray(new int[]{1,2,3}));
    s.setBins(4);
    s.evaluateIntegerBins(0,4);
    assertEquals(2,s.getMean());
    assertEquals(2,s.getMedian());
    assertEquals(1,s.getSdv(),1e-14);
    assertEquals(PIN ? 0 : 1,s.getMin());
    assertEquals(PIN ? 0 : 3,s.getMax());
    s.evaluate(0,4);
  }

  @Test void negativeIntegers() {
    var s = stats(-3,-2,-1);
    s.evaluate(-4,0);
    assertEquals(PIN ? -2 : -3,s.getMinAsInt());
    assertEquals(PIN ? -1 : -2,s.getMedianAsInt());
    assertEquals(PIN ? 0 : -1,s.getMaxAsInt());
    var rounded = stats(-3.6,-2.5,-1.4);
    rounded.evaluate(-5,0);
    assertEquals(PIN ? -3 : -4,rounded.getMinAsInt());
    assertEquals(-2,rounded.getMedianAsInt());
    assertEquals(PIN ? 0 : -1,rounded.getMaxAsInt());
  }

  @Test void ranks() {
    var s = stats(4,2,3,1);
    assertEquals(1,s.getQuartile(0));
    assertEquals(1.5,s.getQuartile(.25));
    assertEquals(2.5,s.getQuartile(.5));
    assertEquals(3.5,s.getQuartile(.75));
    assertThrows(RuntimeException.class,() -> s.getQuartile(-.1));
    assertArrayEquals(new double[]{1,2,3,4},s.getData().get());
  }

  @Test void lastRank() {
    for (var s : List.of(stats(2),stats(2,1),stats(0,2,1))) {
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class,() -> s.getQuartile(1));
      else assertEquals(2,s.getQuartile(1));
    }
  }

  @Test void finiteMidpoint() {
    for (double value : new double[]{Double.MAX_VALUE,-Double.MAX_VALUE}) {
      double median = stats(value,value).getQuartile(.5);
      assertEquals(PIN ? Math.copySign(Double.POSITIVE_INFINITY,value) : value,median);
    }
    assertEquals(Double.MIN_VALUE,stats(Double.MIN_VALUE,Double.MIN_VALUE).getQuartile(.5));
    assertEquals(0,stats(Double.MAX_VALUE,-Double.MAX_VALUE).getQuartile(.5));
  }

  @Test void appendAfterSummary() {
    var s = stats(1,2,3,4,5);
    s.evaluate(0,7);
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.add(6));
    } else {
      s.add(6);
      assertTrue(s.toString().contains("Values\t6"));
      assertEquals(3.5,s.getMedian());
    }
  }

  @Test void factories() {
    var da = new DoubleArray(new double[]{5,1,4,2,3});
    var ia = new IntArray(new int[]{1,2,3,4,5});
    assertEquals(3,StatisticsOverview.get(da).avr);
    for (var m : List.of(StatisticsOverview.getMedianOverview(da),
        StatisticsOverview.getMedianOverview(ia),
        StatisticsOverview.getMedianOverview(List.of(1,2,3,4,5)))) {
      assertTrue(m.areAllFinite());
      assertEquals(1,m.percentile05);
      assertEquals(2,m.percentile25);
      assertEquals(3,m.median);
      assertEquals(4,m.percentile75);
      assertEquals(5,m.percentile95);
      assertFalse(m.toString().isEmpty());
      m.percentile25 = Double.NaN;
      assertFalse(m.areAllFinite());
    }
  }

  @Test void textFormats() {
    var da = new DoubleArray(new double[]{5,1,4,2,3});
    var ia = new IntArray(new int[]{1,2,3,4,5});
    assertEquals("text\tmean\tsdv\tmedian\tperc05\tperc95",StatisticsOverview.toStringHeader());
    String fields = "\t3.000\t1.581\t3.000\t1.000\t5.000";
    assertEquals("sample"+fields,StatisticsOverview.toString(da,"sample"));
    assertEquals("x\ty"+fields,StatisticsOverview.toString(da,"x","y"));
    assertEquals("sample\t3.0\t1.6\t3.0\t1.0\t5.0",StatisticsOverview.toString(ia,"sample"));
  }
}
