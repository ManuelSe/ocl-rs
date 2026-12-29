import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.regression.linear.simple.LinearRegression;
import com.actelion.research.util.datamodel.PointDouble;
import java.awt.Point;
import org.junit.jupiter.api.Test;

class StraightLineTest {
  private static final boolean PIN = true;

  @Test
  void diagnostics() {
    // Residual pattern (1,-2,1) is orthogonal to both 1 and x.
    for (int direction : new int[]{-1,1})
      for (double shift : new double[]{-3.5,0,2.25})
        for (double scale : new double[]{-.75,-.125,.25,1,1.25}) {
          var line = new LinearRegression();
          for (int i=-1;i<=1;i++) {
            double x = shift + i*direction;
            line.addPoint(x, 2*x-3 + (i==0 ? -2 : 1)*scale);
          }
          line.calculate();
          assertEquals(2,line.getSlope());
          assertEquals(-3,line.getIntercept());
          assertEquals(shift,line.getXMean());
          assertEquals(2*shift-3,line.getYMean());
          var mean = line.getMean();
          assertEquals(shift+(PIN ? .5 : 0),mean.x);
          assertEquals(2*shift-3+(PIN ? .5 : 0),mean.y);
          var again = line.regress();
          for (int i=-1;i<=1;i++) {
            double residual = (i==0 ? -2 : 1)*scale;
            double expected = PIN ? (int)residual : residual;
            var point = line.getResiduals().get(i+1);
            assertEquals(shift+i*direction,point.x);
            assertEquals(expected,point.y);
            assertEquals(expected,again.get(i+1).y);
            assertEquals(residual,line.getValues().get(i+1).y-line.getY(point.x));
          }
        }
  }

  @Test
  void suppliedPoints() {
    var line = new LinearRegression();
    var first = new Point(0,5);
    line.addPoint(first);
    first.translate(100,100);
    line.addPoint(new PointDouble(1,3));
    line.addPoint(2,1);
    line.calculate();
    assertEquals(-2,line.getSlope());
    assertEquals(5,line.getIntercept());
    assertEquals(-1,line.getY(3));
    assertArrayEquals(new double[]{0,1,2},line.getValuesAsArrayX().get());
    assertArrayEquals(new double[]{5,3,1},line.getValuesAsArrayY().get());
    var xy = line.getValuesAsArray();
    assertArrayEquals(line.getValuesAsArrayX().get(),xy[0]);
    assertArrayEquals(line.getValuesAsArrayY().get(),xy[1]);
    for (var residual : line.getResiduals()) assertEquals(0,residual.y);
    line.setSlope(4);
    assertEquals(9,line.getY(1));
    line.clear();
    assertTrue(line.getValues().isEmpty());
    line.addPoint(-1,2);
    line.addPoint(1,4);
    line.calculate();
    assertEquals(1,line.getSlope());
    assertEquals(3,line.getIntercept());
    assertEquals(2,line.getResiduals().size());
  }

  @Test
  void pointCoordinates() {
    var p = new PointDouble(new Point(-3,4));
    var q = new PointDouble();
    assertEquals(5,PointDouble.euclideanDist(p,q));
    q.set(p);
    p.set(-1.5,2);
    assertEquals(2.5,PointDouble.euclideanDist(q,p));
    assertEquals(-3,q.x);
  }
}
