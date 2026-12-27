import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class PrecisionTest {
    private static final boolean PIN = true;

    @Test void infinitySigns() {
        double pos = Double.POSITIVE_INFINITY, neg = Double.NEGATIVE_INFINITY;
        assertEquals(PIN, Math.equals(pos,neg));
        assertEquals(PIN, Math.equals(neg,pos));
    }

    @Test void scalarControls() {
        for (double x : new double[]{Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY}) {
            assertTrue(Math.equals(x,x));
            for (double y : new double[]{Double.NaN,Double.MAX_VALUE,-Double.MAX_VALUE,0}) {
                assertFalse(Math.equals(x,y));
                assertFalse(Math.equals(y,x));
            }
        }
        assertFalse(Math.equals(Double.NaN,Double.NaN));
        assertTrue(Math.equals(0.,-0.));
        assertFalse(Math.equals(0.,Double.MIN_VALUE));
        for (int exp=-900; exp<=900; exp+=30) {
            double x = Math.scalb(1.0,exp);
            assertTrue(Math.equals(x,Math.nextUp(x)));
            assertFalse(Math.equals(x,Math.nextUp(Math.nextUp(x))));
        }
    }

    @Test void unpairedNaN() {
        for (float f : new float[]{1,0,-2,Float.POSITIVE_INFINITY,Float.NEGATIVE_INFINITY}) {
            for (int i=0; i<2; i++) {
                float[] a = {2, i == 0 ? f : Float.NaN}, b = {2, i == 1 ? f : Float.NaN};
                double[] x = {a[0],a[1]}, y = {b[0],b[1]};
                assertEquals(PIN, Math.equals(x,y));
                assertEquals(PIN, Math.equals(a,b));
                assertEquals(PIN, Math.equals(new float[][]{a},new float[][]{b}));
                assertEquals(PIN, Math.equals(new double[][]{x},new double[][]{y}));
                assertEquals(PIN, Math.equals(x,y,.125));
                assertEquals(PIN, Math.equals(a,b,.125f));
                assertEquals(PIN, Math.equals(new float[][]{a},new float[][]{b},.125f));
                assertEquals(PIN, Math.equals(new double[][]{x},new double[][]{y},.125));
            }
        }
    }

    @Test void arrayControls() {
        float[] a = {Float.NaN,Float.POSITIVE_INFINITY,0,1};
        float[] b = {Float.NaN,Float.POSITIVE_INFINITY,-0f,1.125f};
        double[] x = {Double.NaN,Double.NEGATIVE_INFINITY,0,1};
        double[] y = {Double.NaN,Double.NEGATIVE_INFINITY,-0.,1.125};
        for (float eps : new float[]{.0625f,.125f,.25f}) {
            assertEquals(eps>=.125f, Math.equals(x,y,eps));
            assertEquals(eps>=.125f, Math.equals(a,b,eps));
            assertEquals(eps>=.125f, Math.equals(new float[][]{a},new float[][]{b},eps));
            assertEquals(eps>=.125f, Math.equals(new double[][]{x},new double[][]{y},eps));
        }
        assertTrue(Math.equals(a,a.clone()));
        assertTrue(Math.equals(x,x.clone()));
        assertThrows(IllegalArgumentException.class, () -> Math.equals(x,y,0.0));
        assertThrows(IllegalArgumentException.class, () -> Math.equals(a,new float[2]));
    }
}
