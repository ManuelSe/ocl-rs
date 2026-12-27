import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import smile.math.Math;

class MatrixShapesTest {
    private static final boolean PIN = true;

    @Test void mismatchedRows() {
        int[][] x={{1},{2}}, y={{1},{2,3}};
        double[][] a={{1},{2}}, b={{1},{2,3}};
        float[][] p={{1},{2}}, q={{1},{2,3}};
        Integer[][] c={{1},{2}}, d={{1},{2,3}};
        int[][] target={{8},{9}};
        if (PIN) {
            assertTrue(Math.equals(x,y));
            assertTrue(Math.equals(a,b));
            assertTrue(Math.equals(p,q));
            assertTrue(Math.equals(c,d));
            assertThrows(ArrayIndexOutOfBoundsException.class,()->Math.equals(y,x));
            assertThrows(ArrayIndexOutOfBoundsException.class,()->Math.copy(y,target));
            assertArrayEquals(new int[]{1},target[0]);
            assertThrows(ArrayIndexOutOfBoundsException.class,()->Math.equals(new int[0][],x));
            assertThrows(ArrayIndexOutOfBoundsException.class,()->Math.copy(new float[0][],new float[0][]));
        } else {
            assertThrows(IllegalArgumentException.class,()->Math.equals(x,y));
            assertThrows(IllegalArgumentException.class,()->Math.equals(y,x));
            assertThrows(IllegalArgumentException.class,()->Math.equals(a,b));
            assertThrows(IllegalArgumentException.class,()->Math.equals(p,q));
            assertThrows(IllegalArgumentException.class,()->Math.equals(c,d));
            assertThrows(IllegalArgumentException.class,()->Math.copy(y,target));
            assertArrayEquals(new int[]{8},target[0]);
            assertThrows(IllegalArgumentException.class,()->Math.copy(p,q));
            assertThrows(IllegalArgumentException.class,()->Math.copy(a,b));
            assertThrows(IllegalArgumentException.class,()->Math.equals(new int[0][],x));
            assertTrue(Math.equals(new Integer[0][],new Integer[0][]));
            Math.copy(new float[0][],new float[0][]);
            for (int i=0;i<64;i++) for (int j=0;j<64;j++) {
                int[][] u=rows(i), v=rows(j);
                if (i==j) {
                    assertTrue(Math.equals(u,v));
                    Math.copy(u,v);
                    assertTrue(Arrays.deepEquals(u,v));
                } else {
                    assertThrows(IllegalArgumentException.class,()->Math.equals(u,v));
                    assertThrows(IllegalArgumentException.class,()->Math.copy(u,v));
                }
            }
        }
    }

    private static int[][] rows(int n) {
        return new int[][]{new int[n%4],new int[(n/4)%4],new int[n/16]};
    }

    @Test void matchingRows() {
        int[][] a={{1,2},{3}};
        float[][] b={{1,2},{3}};
        double[][] c={{1,2},{3}};
        String[][] d={{"1","2"},{"3"}};
        int[][] i=Math.clone(a);
        float[][] f=Math.clone(b);
        double[][] r=Math.clone(c);
        i[0][0]=0;
        f[0][0]=0;
        r[0][0]=0;
        assertFalse(Math.equals(i,a));
        assertFalse(Math.equals(f,b));
        assertFalse(Math.equals(r,c));
        assertFalse(Math.equals(d,new String[][]{{"1","2"},{"4"}}));
        assertTrue(Math.equals(d,new String[][]{{"1","2"},{"3"}}));
        Math.copy(a,i);
        Math.copy(b,f);
        Math.copy(c,r);
        assertArrayEquals(new int[]{1,2},i[0]);
        assertArrayEquals(new float[]{1,2},f[0]);
        assertArrayEquals(new double[]{1,2},r[0]);
        assertTrue(Math.equals(i,a));
        assertTrue(Math.equals(f,b));
        assertTrue(Math.equals(r,c));
        assertThrows(IllegalArgumentException.class,()->Math.copy(a,new int[2][3]));
        assertThrows(IllegalArgumentException.class,()->Math.equals(c,new double[1][2]));
    }

    @Test void swapsAndCopies() {
        int[] a={1,3}, i={0,0};
        float[] b={1,3}, f={0,0};
        double[] c={1,3}, r={0,0};
        String[] d={"1","3"}, s={"0","0"};
        Math.swap(a,0,1);
        Math.swap(b,0,1);
        Math.swap(c,0,1);
        Math.swap(d,0,1);
        Math.swap(a,i);
        Math.swap(b,f);
        Math.swap(c,r);
        Math.swap(d,s);
        assertArrayEquals(new int[]{3,1},i);
        assertArrayEquals(new float[]{3,1},f);
        assertArrayEquals(new double[]{3,1},r);
        assertArrayEquals(new String[]{"3","1"},s);
        assertArrayEquals(new String[]{"0","0"},d);
        assertTrue(Math.equals(d,new String[]{"0","0"}));
        assertFalse(Math.equals(d,s));
        Math.copy(i,a);
        Math.copy(f,b);
        Math.copy(r,c);
        assertTrue(Math.equals(i,a));
        assertArrayEquals(f,b);
        assertArrayEquals(r,c);
        assertThrows(IllegalArgumentException.class,()->Math.swap(s,new String[0]));
        assertThrows(IllegalArgumentException.class,()->Math.copy(f,new float[1]));
    }

    @Test void inPlaceArithmetic() {
        double[] x={2,-3}, y={4,5};
        Math.plus(y,x);
        assertArrayEquals(new double[]{6,2},y);
        Math.minus(y,x);
        assertArrayEquals(new double[]{4,5},y);
        assertSame(y,Math.axpy(2,x,y));
        assertArrayEquals(new double[]{8,-1},y);
        assertArrayEquals(new double[]{2,-3},x);
        Math.scale(-.5,x,y);
        assertArrayEquals(new double[]{-1,1.5},y);
        Math.scale(2.,y);
        assertArrayEquals(new double[]{-2,3},y);
        assertArrayEquals(new double[]{4,9},Math.pow(y,2));
        assertArrayEquals(new double[]{-2,3},y);
        assertThrows(IllegalArgumentException.class,()->Math.axpy(1.,x,new double[1]));
        int[] u=Math.unique(new int[]{3,-1,3,4,-1});
        Arrays.sort(u);
        assertArrayEquals(new int[]{-1,3,4},u);
        String[] v=Math.unique(new String[]{"b","a","b"});
        Arrays.sort(v);
        assertArrayEquals(new String[]{"a","b"},v);
        double[][] data={{3,4},{-1,5},{0,-2}};
        int[][] order=Math.sort(data);
        assertArrayEquals(new int[]{1,2,0},order[0]);
        assertArrayEquals(new int[]{2,0,1},order[1]);
        assertArrayEquals(new double[]{3,4},data[0]);
        assertTrue(Math.isZero(0f));
        assertFalse(Math.isZero(.25f,.25f));
        assertTrue(Math.isZero(0.));
        assertFalse(Math.isZero(.25,.25));
    }
}
