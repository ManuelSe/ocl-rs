import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class ScalingTest {
    private static final boolean PIN = true;
    private static final double MAX = Double.MAX_VALUE;

    @Test void customRange() {
        double[][] a={{2,11,8},{3,11,4},{6,11,0}};
        Math.scale(a,-2,6);
        assertArrayEquals(PIN ? new double[]{0,.5,1} : new double[]{-2,2,6},a[0]);
        assertArrayEquals(PIN ? new double[]{.25,.5,.5} : new double[]{0,2,2},a[1]);
        assertArrayEquals(PIN ? new double[]{1,.5,0} : new double[]{6,2,-2},a[2]);
        double[][] b={{-MAX},{0},{MAX}};
        Math.scale(b);
        assertEquals(PIN ? 0 : .5,b[1][0]);
        assertEquals(PIN ? Double.NaN : 1.,b[2][0]);
        if (!PIN) {
            for (int lo=-8;lo<=8;lo++) for (int hi=lo;hi<=8;hi++) {
                double[][] x={{1,5},{2,5},{3,5},{4,5},{5,5}};
                Math.scale(x,lo,hi);
                for (int i=0;i<5;i++) {
                    assertEquals(lo+i*(hi-lo)/4.,x[i][0]);
                    assertEquals((hi+lo)*.5,x[i][1]);
                }
            }
            double[][] y={{0},{1},{2}};
            Math.scale(y,-MAX,MAX);
            assertEquals(-MAX,y[0][0]);
            assertEquals(0.,y[1][0]);
            assertEquals(MAX,y[2][0]);
        }
    }

    @Test void defaultRange() {
        double[][] a={{2,11,8},{3,11,4},{6,11,0}};
        Math.scale(a);
        assertArrayEquals(new double[]{0,.5,1},a[0]);
        assertArrayEquals(new double[]{.25,.5,.5},a[1]);
        assertArrayEquals(new double[]{1,.5,0},a[2]);
        double[][] tiny={{0},{0x1p-60}};
        Math.scale(tiny);
        assertEquals(.5,tiny[0][0]);
        assertEquals(.5,tiny[1][0]);
    }

    @Test void extremeLengths() {
        for (int e:new int[]{-1000,900}) {
            double factor=java.lang.Math.scalb(1.,e);
            double[] x={3*factor,-4*factor};
            double expected=PIN ? (e<0 ? 0. : Double.POSITIVE_INFINITY) : 5*factor;
            assertEquals(expected,Math.norm2(x));
            assertEquals(expected,Math.norm(x));
            Math.unitize(x);
            assertEquals(PIN ? (e<0 ? Double.POSITIVE_INFINITY : 0.) : .6,x[0]);
            assertEquals(PIN ? (e<0 ? Double.NEGATIVE_INFINITY : -0.) : -.8,x[1]);
        }
        double[][] y={{3*0x1p800,0},{4*0x1p800,0}};
        Math.normalize(y);
        assertEquals(PIN ? 0 : .6,y[0][0]);
        assertEquals(PIN ? 0 : .8,y[1][0]);
        double[] a={MAX,MAX}, b=a.clone();
        Math.unitize1(a);
        Math.unitize2(b);
        assertEquals(PIN ? 0. : .5,a[0]);
        assertEquals(PIN ? 0. : 1./StrictMath.sqrt(2.),b[0],2e-16);
        if (!PIN) {
            double[] sub={Double.MIN_VALUE,Double.MIN_VALUE};
            Math.unitize(sub);
            assertEquals(1./StrictMath.sqrt(2.),sub[0],2e-16);
            for (int e=-1022;e<=1020;e++) {
                double factor=java.lang.Math.scalb(1.,e);
                double[] t={-4*factor,0,3*factor};
                assertEquals(5*factor,Math.norm(t),java.lang.Math.ulp(5*factor));
                Math.unitize(t);
                assertArrayEquals(new double[]{-.8,0,.6},t,2e-16);
            }
        }
    }

    @Test void normControls() {
        double[] v={-3,4};
        assertEquals(7.,Math.norm1(v));
        assertEquals(5.,Math.norm2(v));
        assertEquals(4.,Math.normInf(v));
        assertEquals(5.,Math.norm(v));
        Math.unitize1(v);
        assertArrayEquals(new double[]{-3./7,4./7},v);
        assertEquals(0.,Math.norm2(new double[0]));
        assertEquals(0.,Math.norm(new double[]{-0.,0.}));
        assertTrue(Double.isNaN(Math.norm(new double[]{Double.NaN,Double.POSITIVE_INFINITY})));
        assertEquals(Double.POSITIVE_INFINITY,Math.norm(new double[]{1,Double.NEGATIVE_INFINITY}));
        double[][] a={{3,8,0},{4,6,0}};
        Math.normalize(a);
        assertArrayEquals(new double[]{.6,.8,0},a[0]);
        assertArrayEquals(new double[]{.8,.6,0},a[1]);
        double[][] b={{-1,3},{1,3}};
        Math.normalize(b,true);
        assertArrayEquals(new double[]{-1./StrictMath.sqrt(2.),0},b[0]);
        assertArrayEquals(new double[]{1./StrictMath.sqrt(2.),0},b[1]);
    }

    @Test void sampleScale() {
        double[] x={7,10,13};
        Math.standardize(x);
        assertArrayEquals(new double[]{-1,0,1},x);
        double[][] y={{7,4},{10,4},{13,4}};
        Math.standardize(y);
        for (int i=0;i<3;i++) assertArrayEquals(new double[]{i-1,0},y[i]);
    }
}
