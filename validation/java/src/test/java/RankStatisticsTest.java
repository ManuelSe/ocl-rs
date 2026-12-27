import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class RankStatisticsTest {
    private static final boolean PIN = true;
    private static final double EPS=2e-15;

    @Test void reversedRanks() {
        int n=2048;
        int[] a=new int[n], b=new int[n];
        float[] p=new float[n], q=new float[n];
        double[] x=new double[n], y=new double[n];
        for (int i=0;i<n;i++) {
            x[i]=p[i]=a[i]=i;
            y[i]=q[i]=b[i]=n-1-i;
        }
        double expected=PIN ? 8388607. : -1.;
        assertEquals(expected,Math.spearman(a,b),EPS);
        assertEquals(expected,Math.spearman(p,q),EPS);
        assertEquals(expected,Math.spearman(x,y),EPS);
        if (!PIN) {
            for (int size:new int[]{1289,1290,1291,1292,4096,65536}) {
                int[] u=new int[size], v=new int[size];
                for (int i=0;i<size;i++) {
                    u[i]=i/3;
                    v[i]=-u[i];
                }
                assertEquals(-1.,Math.spearman(u,v),EPS);
            }
        }
    }

    @Test void rankControls() {
        int[] x={1,2,2,4}, y={0,2,1,3};
        // Centered ranks (-1.5,0,0,1.5) and (-1.5,.5,-.5,1.5).
        assertEquals(4.5/StrictMath.sqrt(22.5),Math.spearman(x,y),EPS);
        assertEquals(1.,Math.spearman(x,x),EPS);
        assertArrayEquals(new int[]{1,2,2,4},x);
        assertArrayEquals(new int[]{0,2,1,3},y);
        assertThrows(IllegalArgumentException.class,()->Math.spearman(x,new int[3]));
    }

    @Test void pairOrdering() {
        int[] a={Integer.MIN_VALUE,0,Integer.MAX_VALUE}, b={-1,0,1};
        assertEquals(PIN ? 1./3 : 1.,Math.kendall(a,b),EPS);
        double v=0x1p-700;
        assertEquals(PIN ? 0. : 1.,Math.kendall(new double[]{0,v,2*v},new double[]{0,v,2*v}),EPS);
        if (!PIN) {
            int[] edge={Integer.MIN_VALUE,-1,0,1,Integer.MAX_VALUE};
            for (int i:edge) for (int j:edge) for (int k:edge) {
                int[] u={i,j,k};
                int c=Integer.compare(j,i)+Integer.compare(k,i)+Integer.compare(k,j);
                int n=(i==j ? 0:1)+(i==k ? 0:1)+(j==k ? 0:1);
                assertEquals(c/StrictMath.sqrt(3.*n),Math.kendall(u,b),EPS);
            }
        }
    }

    @Test void pairControls() {
        assertEquals(5./StrictMath.sqrt(30),Math.kendall(new int[]{1,2,2,4},new int[]{0,2,1,3}),EPS);
        assertEquals(-1.,Math.kendall(new float[]{1,2,3},new float[]{3,2,1}),EPS);
        assertEquals(-1.,Math.kendall(new double[]{1,2,3},new double[]{3,2,1}),EPS);
        assertTrue(Double.isNaN(Math.kendall(new int[]{1,1},new int[]{2,3})));
        assertThrows(IllegalArgumentException.class,()->Math.kendall(new int[1],new int[2]));
    }

    @Test void varianceProduct() {
        for (int e:new int[]{-400,400}) {
            double u=java.lang.Math.scalb(1.,e);
            double[] x={-u,0,u}, y={u,0,-u};
            assertEquals(u*u,Math.var(x));
            assertEquals(u*u,Math.cov(x,x));
            double expected=PIN ? (e<0 ? Double.POSITIVE_INFINITY : 0.) : 1.;
            assertEquals(expected,Math.cor(x,x));
            assertEquals(-expected,Math.cor(x,y));
            assertEquals(-1.,Math.cor(new double[][]{{-u,u},{0,0},{u,-u}})[0][1]);
        }
        if (!PIN) {
            for (int e=-500;e<=500;e+=10) for (int f=-500;f<=500;f+=10) {
                double u=java.lang.Math.scalb(1.,e), v=java.lang.Math.scalb(1.,f);
                assertEquals(-1.,Math.cor(new double[]{-u,0,u},new double[]{v,0,-v}),EPS);
            }
        }
    }

    @Test void covarianceControls() {
        int[] a={-1,0,1},b={2,0,-2};
        float[] x={-1,0,1},y={2,0,-2};
        assertEquals(-2.,Math.cov(a,b));
        assertEquals(-1.,Math.cor(a,b));
        assertEquals(-2.,Math.cov(x,y));
        assertEquals(-1.,Math.cor(x,y));
        double[][] data={{-1,2},{0,0},{1,-2}};
        assertArrayEquals(new double[]{1,-2},Math.cov(data)[0]);
        assertArrayEquals(new double[]{-2,4},Math.cov(data,new double[2])[1]);
        assertArrayEquals(new double[]{1,-1},Math.cor(data,new double[2])[0]);
        assertTrue(Double.isNaN(Math.cor(a,new int[3])));
        assertThrows(IllegalArgumentException.class,()->Math.cor(new double[2],new double[2]));
        assertThrows(IllegalArgumentException.class,()->Math.cov(x,new float[2]));
    }
}
