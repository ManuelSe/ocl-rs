import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.linear.pls.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class LatentScoreTest {
  private static final double EPS = 1e-10;

  @Test
  void orthogonalScores() {
    // Orthogonal centered columns with squared lengths 4 and 16.
    var x = new Matrix(new double[][]{{1,2},{-1,2},{1,-2},{-1,-2}});
    var y = new Matrix(new double[][]{{8},{4},{-4},{-8}});
    var data = new com.actelion.research.util.datamodel.ModelXYIndex();
    data.X = x;
    data.Y = y;
    var model = new PLSRegressionModelCalculator(new ParameterPLS(2));
    model.createModel(data);
    assertEquals(4.0/3,model.getXvar().get(0,0),EPS);
    assertEquals(16.0/3,model.getXvar().get(0,1),EPS);
    var modelScores = model.getT(x);
    for (int mode=0; mode<3; mode++) {
      var fit = new SimPLS();
      if (mode==0) fit.simPlsSave(x,y,2);
      if (mode==1) fit.simPlsSaveExplainedVariance(x,y,2);
      if (mode==2) fit.simPlsSave(x,y,new Matrix(new double[][]{{2,3}}),
                                  new Matrix(new double[][]{{13}}),2);
      var t = fit.getT();
      var projected = fit.getT(x);
      assertEquals(2,t.cols());
      assertEquals(4,t.rows());
      for (int j=0;j<2;j++) {
        double norm = 0, cross = 0, normV = 0;
        for (int i=0;i<4;i++) {
          norm += t.get(i,j)*t.get(i,j);
          cross += t.get(i,j)*t.get(i,1-j);
          assertEquals(modelScores.get(i,j),projected.get(i,j),EPS);
          assertEquals(t.get(i,j),projected.get(i,j),EPS);
          double restored = 0;
          for (int k=0;k<2;k++) restored += t.get(i,k)*fit.getP().get(j,k);
          assertEquals(x.get(i,j),restored,EPS);
        }
        for (int k=0;k<2;k++) normV += fit.getV().get(k,j)*fit.getV().get(k,j);
        assertEquals(1,norm,EPS);
        assertEquals(0,cross,EPS);
        assertEquals(1,normV,EPS);
        double coefficient = 0;
        for (int k=0;k<2;k++) coefficient += fit.getR().get(j,k)*fit.getQ().get(0,k);
        assertEquals(2+j,coefficient,EPS);
      }
      assertEquals(4,fit.getU().rows());
      assertEquals(2,fit.getU().cols());
      if (mode==1) {
        for (Matrix scores : List.of(fit.getExplainedVarX(),fit.getExplainedVarY(),
                                      fit.getExplainedVarS())) {
          assertEquals(1,scores.get(0,1),EPS);
        }
        assertTrue(fit.toString(3).contains("T:"));
      }
    }
  }

  @Test
  void settings() throws Exception {
    var p = new ParameterPLS();
    assertEquals(3,p.getFactors());
    assertTrue(p.isCenterData());
    var calc = new PLSRegressionModelCalculator();
    assertEquals(15,calc.getParameter().getFactors());
    p.setCenterData(false);
    p.setFactors(2);
    var copy = new ParameterPLS(p);
    assertFalse(copy.isCenterData());
    assertEquals(p,copy);
    assertEquals(0,p.compareTo(copy));
    copy.setFactors(4);
    assertTrue(p.compareTo(copy)<0);
    assertTrue(copy.compareTo(p)>0);
    assertNotEquals(p,copy);
    copy.copy(p);
    assertEquals(2,copy.getFactors());
    assertTrue(ParameterPLS.getHeader().contains("Factors"));
    assertTrue(p.toString().contains("factors=2"));
    var decoded = new ParameterPLS();
    decoded.read(p.write2String());
    assertEquals(2,decoded.getFactors());
    // Only the factor count is written as a PLS property.
    assertTrue(decoded.isCenterData());
  }
}
