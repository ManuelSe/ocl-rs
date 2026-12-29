import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import smile.math.Math;
import smile.math.SparseArray;

class ArithmeticTest {
    private static final boolean PIN = true;
    private static final int LO = Integer.MIN_VALUE, HI = Integer.MAX_VALUE;

    @Test void totalAndMean() {
        int[] min = {LO}, large = {HI,HI};
        if (PIN) {
            assertThrows(ArithmeticException.class, () -> Math.sum(min));
            assertThrows(ArithmeticException.class, () -> Math.mean(large));
        } else {
            assertEquals(LO, Math.sum(min));
            assertEquals(HI, Math.mean(large));
            assertEquals(LO, Math.mean(new int[]{LO,LO}));
        }
    }

    @Test void sumControls() {
        assertEquals(-1,Math.sum(new int[]{LO,HI}));
        assertEquals(HI,Math.sum(new int[]{HI,30,-30}));
        assertThrows(ArithmeticException.class, () -> Math.sum(new int[]{HI,1}));
        assertThrows(ArithmeticException.class, () -> Math.sum(new int[]{LO,-1}));
        assertEquals(0,Math.sum(new int[0]));
        assertTrue(Double.isNaN(Math.mean(new int[0])));
        assertEquals(-.5,Math.mean(new int[]{LO,HI}));
    }

    @Test void largeProducts() {
        int[] a = {65536,-1};
        assertEquals(PIN ? 1. : 4294967297.,Math.dot(a,a));
        float[] x = {0x1.0p80f}, y = {0x1.0p-80f};
        assertEquals(PIN ? Double.POSITIVE_INFINITY : 0x1.0p160,Math.dot(x,x));
        assertEquals(PIN ? 0. : 0x1.0p-160,Math.dot(y,y));
    }

    @Test void dotControls() {
        assertEquals(0.,Math.dot(new int[]{3,-4}, new int[]{4,3}));
        assertEquals(-25.,Math.dot(new float[]{-3,-4},new float[]{3,4}));
        assertEquals(25.,Math.dot(new double[]{3,4},new double[]{3,4}));
        assertThrows(IllegalArgumentException.class, () -> Math.dot(new int[1],new int[0]));
        assertThrows(IllegalArgumentException.class, () -> Math.dot(new float[1],new float[0]));
    }

    @Test void wideDifferences() {
        int[] a = {HI}, b = {LO};
        assertEquals(PIN ? 1. : 4294967295.,Math.distance(a,b));
        assertEquals(PIN ? 1. : 0x1.fffffffc00000p63,Math.squaredDistance(b,a));
        float[] x = {Float.MAX_VALUE}, y = {-Float.MAX_VALUE};
        assertEquals(PIN ? Double.POSITIVE_INFINITY : 2.*Float.MAX_VALUE,Math.distance(y,x));
    }

    @Test void denseControl() {
        assertEquals(25.,Math.squaredDistance(new int[]{2,-1},new int[]{5,3}));
        assertEquals(5.,Math.distance(new float[]{2,-1},new float[]{5,3}));
        assertEquals(5.,Math.distance(new double[]{2,-1},new double[]{5,3}));
        assertThrows(IllegalArgumentException.class, () -> Math.squaredDistance(new int[0],new int[2]));
        assertThrows(IllegalArgumentException.class, () -> Math.squaredDistance(new float[0],new float[2]));
    }

    static SparseArray sparse(double... v) {
        var a = new SparseArray();
        for (int i=0;i<v.length;i++) if (v[i]!=0) a.append(i,v[i]);
        return a;
    }

    @Test void unmatchedTail() {
        SparseArray a = sparse(3,0,0), b = sparse(0,4,0);
        assertEquals(PIN ? 9. : 25.,Math.squaredDistance(a,b));
        assertEquals(PIN ? 3. : 5.,Math.distance(b,a));
        assertEquals(PIN ? 0. : 3.,Math.distance(a,sparse()));
        if (!PIN) {
            for (int u=0; u<64; u++) for (int v=0; v<64; v++) {
                double[] x = new double[6], y = new double[6];
                for (int j=0;j<6;j++) {
                    if ((u & 1<<j)!=0) x[j] = j+1;
                    if ((v & 1<<j)!=0) y[j] = -j-1;
                }
                assertEquals(Math.squaredDistance(x,y),Math.squaredDistance(sparse(x),sparse(y)));
            }
        }
    }

    @Test void sparseControl() {
        SparseArray a = sparse(1,0,4), b = sparse(1,0,-1);
        assertEquals(25.,Math.squaredDistance(a,b));
        assertEquals(0.,Math.distance(a,a));
        assertEquals(-3.,Math.dot(a,b));
        assertEquals(0.,Math.dot(sparse(3,0),sparse(0,4)));
        assertEquals(2,a.size());
        assertEquals(1.,a.get(0));
        assertEquals(0.,a.get(1));
        assertTrue(sparse().isEmpty());
    }

    @Test void shiftedVariance() {
        double a = 0x1.0p30;
        assertEquals(PIN ? -8589934592. : 0.,Math.var(new int[]{65536,65536}));
        assertEquals(PIN ? 0. : 2.,Math.var(new double[]{a,a+2}));
        assertEquals(PIN ? Double.POSITIVE_INFINITY : 0.,Math.var(new float[]{0x1.0p80f,0x1.0p80f}));
        assertEquals(PIN ? 0. : java.lang.Math.sqrt(2.),Math.colSds(new double[][]{{a},{a+2}})[0]);
        if (!PIN) {
            for (int shift : new int[]{LO+4,-70000,0,70000,HI-4}) {
                int[] values = {shift+3,shift-3,shift};
                assertEquals(9.,Math.var(values));
                assertEquals(3.,Math.sd(values));
            }
        }
    }

    @Test void varianceControl() {
        double high = 0x1.0p511;
        assertEquals(0x1.0p1023,Math.var(new double[]{high,-high}));
        assertEquals(java.lang.Math.sqrt(0x1.0p1023),Math.colSds(new double[][]{{high},{-high}})[0]);
        assertEquals(9.,Math.var(new int[]{0,3,-3}));
        assertEquals(3.,Math.sd(new float[]{0,3,-3}));
        assertEquals(3.,Math.sd(new double[]{0,3,-3}));
        double[][] rows = {{3,2},{-3,2},{0,2}};
        assertArrayEquals(new double[]{3,0},Math.colSds(rows));
        assertArrayEquals(new double[]{3,0},Math.rowSds(Math.transpose(rows)));
        assertThrows(IllegalArgumentException.class, () -> Math.var(new int[1]));
        assertThrows(IllegalArgumentException.class, () -> Math.var(new float[0]));
        assertThrows(IllegalArgumentException.class, () -> Math.var(new double[1]));
    }

    @Test void denseSquares() {
        assertEquals(0., Math.squaredDistance(new double[0], new double[0]));
        assertThrows(IllegalArgumentException.class,
                () -> Math.squaredDistance(new double[1], new double[0]));
        // A mismatch at a site of weight 2^j adds 4^j regardless of sign.
        for (int a = 0; a < 64; a++) for (int b = 0; b < 64; b++) {
            double[] x = new double[6], y = new double[6];
            int expected = 0;
            for (int j = 0; j < 6; j++) {
                int mask = 1 << j;
                x[j] = (a & mask) - 31;
                y[j] = (b & mask) - 31;
                if (((a ^ b) & mask) != 0) expected |= 1 << (2*j);
            }
            assertEquals((double)expected, Math.squaredDistance(x, y));
            assertEquals((double)expected, Math.squaredDistance(y, x));
        }
    }
}
