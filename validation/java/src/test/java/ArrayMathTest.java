import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class ArrayMathTest {
    private static final boolean PIN = true;

    @Test void concatenation() {
        int[][] a = {{1},{2,3}};
        float[][] b = {{1},{2,3}};
        double[][] c = {{1},{2,3}};
        String[][] d = {{"a"},{"b","c"}};
        assertArrayEquals(PIN ? new int[]{1,2,3,0} : new int[]{1,2,3},Math.c(a));
        assertArrayEquals(PIN ? new float[]{1,2,3,0} : new float[]{1,2,3},Math.cbind(b));
        assertArrayEquals(PIN ? new double[]{1,2,3,0} : new double[]{1,2,3},Math.c(c));
        assertArrayEquals(PIN ? new String[]{"a","b","c",null} : new String[]{"a","b","c"},Math.cbind(d));
        int[][] wide = {{1,2,3},{4,5}};
        if (PIN) {
            assertThrows(ArrayIndexOutOfBoundsException.class,()->Math.cbind(wide));
        } else {
            assertArrayEquals(new int[]{1,2,3,4,5},Math.cbind(wide));
            for (int i=0;i<=4;i++) for (int j=0;j<=4;j++) for (int k=0;k<=4;k++) {
                int[] lengths = {i,j,k};
                int[][] x = new int[3][];
                float[][] y = new float[3][];
                double[][] z = new double[3][];
                String[][] w = new String[3][];
                for (int r=0,n=0;r<3;r++) {
                    x[r]=new int[lengths[r]];
                    y[r]=new float[lengths[r]];
                    z[r]=new double[lengths[r]];
                    w[r]=new String[lengths[r]];
                    for (int t=0;t<lengths[r];t++) {
                        x[r][t]=++n;
                        y[r][t]=n;
                        z[r][t]=n;
                        w[r][t]=Integer.toString(n);
                    }
                }
                int size=i+j+k;
                int[] rx = Math.c(x);
                float[] ry = Math.cbind(y);
                double[] rz = Math.c(z);
                String[] rw = Math.cbind(w);
                assertEquals(size,rx.length);
                assertEquals(size,ry.length);
                assertEquals(size,rz.length);
                assertEquals(size,rw.length);
                assertArrayEquals(rx,Math.cbind(x));
                assertArrayEquals(ry,Math.c(y));
                assertArrayEquals(rz,Math.cbind(z));
                assertArrayEquals(rw,Math.c(w));
                for (int t=0;t<size;t++) {
                    assertEquals(t+1,rx[t]);
                    assertEquals(t+1,ry[t]);
                    assertEquals(t+1,rz[t]);
                    assertEquals(Integer.toString(t+1),rw[t]);
                }
            }
        }
    }

    @Test void arrayControls() {
        int[][] a = {{1,2},{3,4}};
        float[][] b = {{1,2},{3,4}};
        double[][] c = {{1,2},{3,4}};
        String[][] d = {{"a","b"},{"c",null}};
        assertSame(a,Math.rbind(a));
        assertSame(b,Math.rbind(b));
        assertSame(c,Math.rbind(c));
        assertSame(d,Math.rbind(d));
        assertSame(a[0],Math.c(a[0]));
        assertSame(b[0],Math.c(b[0]));
        assertSame(c[0],Math.c(c[0]));
        assertSame(d[0],Math.c(d[0]));
        assertArrayEquals(new int[]{1,2,3,4},Math.cbind(a));
        assertArrayEquals(new float[]{1,2,3,4},Math.c(b));
        assertArrayEquals(new double[]{1,2,3,4},Math.cbind(c));
        assertArrayEquals(new String[]{"a","b","c",null},Math.c(d));
        assertEquals(0,Math.c(new int[0][]).length);
    }

    @Test void wideDeviations() {
        int lo=Integer.MIN_VALUE, hi=Integer.MAX_VALUE;
        assertEquals(PIN ? 0. : hi,Math.mad(new int[]{lo,0,hi}));
        assertEquals(PIN ? 1. : 4294967295.,Math.mad(new int[]{lo,hi}));
        float f=Float.MAX_VALUE;
        assertEquals(PIN ? Double.POSITIVE_INFINITY : 2.*f,Math.mad(new float[]{-f,f}));
        if (!PIN) {
            int[] edge = {lo,lo+1,-1,0,1,hi-1,hi};
            for (int i:edge) for (int j:edge) for (int k:edge) for (int l:edge) {
                long[] x={i,j,k,l};
                Arrays.sort(x);
                long center=x[2];
                for (int t=0;t<x.length;t++) x[t]=java.lang.Math.abs(x[t]-center);
                Arrays.sort(x);
                assertEquals(x[2],Math.mad(new int[]{i,j,k,l}));
            }
        }
    }

    @Test void madControls() {
        int[] a={3,4,5,100,0};
        float[] b={3,4,5,100,0};
        double[] c={3,4,5,100,0};
        assertEquals(1.,Math.mad(a));
        assertEquals(1.,Math.mad(b));
        assertEquals(1.,Math.mad(c));
        Arrays.sort(a);
        Arrays.sort(b);
        Arrays.sort(c);
        assertArrayEquals(new int[]{0,1,1,4,96},a);
        assertArrayEquals(new float[]{0,1,1,4,96},b);
        assertArrayEquals(new double[]{0,1,1,4,96},c);
    }
}
