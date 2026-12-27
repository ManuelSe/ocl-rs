import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class ScalarMathTest {
    private static void bits(double expected, double actual) {
        assertEquals(Double.doubleToLongBits(expected), Double.doubleToLongBits(actual));
    }

    private static void bits(float expected, float actual) {
        assertEquals(Float.floatToIntBits(expected), Float.floatToIntBits(actual));
    }

    @Test void exactAnchors() {
        assertEquals(5, Math.hypot(3,4));
        assertEquals(-1, Math.IEEEremainder(7,2));
        bits(-0.,Math.signum(-0.));
        bits(-0.f,Math.copySign(0.f,-1.f));
        bits(Double.MIN_VALUE,Math.nextUp(0.));
        bits(Float.MIN_VALUE,Math.nextAfter(-0.f,1.));
        assertEquals(1024,Math.getExponent(Double.NaN));
        assertEquals(-127,Math.getExponent(Float.MIN_VALUE));
        assertEquals(0,Math.round(-.5));
        assertEquals(2,Math.rint(2.5));
        assertEquals(3,Math.round(2.5f));
        assertEquals(180.,Math.toDegrees(Math.PI));
        assertEquals(1.,Math.exp(0));
        assertEquals(-3.,Math.cbrt(-27));
    }

    @Test void integerExtremes() {
        for (int i : new int[]{Integer.MIN_VALUE,-1,0,1,Integer.MAX_VALUE}) {
            assertEquals(java.lang.Math.abs(i),Math.abs(i));
            for (int j : new int[]{Integer.MIN_VALUE,0,Integer.MAX_VALUE}) {
                assertEquals(i<j?i:j,Math.min(i,j));
                assertEquals(i>j?i:j,Math.max(i,j));
            }
        }
        for (long i : new long[]{Long.MIN_VALUE,-1,0,1,Long.MAX_VALUE}) {
            assertEquals(java.lang.Math.abs(i),Math.abs(i));
            for (long j : new long[]{Long.MIN_VALUE,0,Long.MAX_VALUE}) {
                assertEquals(i<j?i:j,Math.min(i,j));
                assertEquals(i>j?i:j,Math.max(i,j));
            }
        }
    }

    @Test void realDelegates() {
        double[] cases = {Double.NaN,Double.NEGATIVE_INFINITY,-Double.MAX_VALUE,-4,-1,-0.,
                          0.,Double.MIN_VALUE,Double.MIN_NORMAL,Float.MIN_VALUE,Float.MIN_NORMAL,
                          .5,1.,2.5,Float.MAX_VALUE,Double.MAX_VALUE,Double.POSITIVE_INFINITY};
        for (double x : cases) {
            float f = (float)x;
            bits(java.lang.Math.abs(x),Math.abs(x));
            bits(java.lang.Math.acos(x),Math.acos(x));
            bits(java.lang.Math.asin(x),Math.asin(x));
            bits(java.lang.Math.atan(x),Math.atan(x));
            bits(java.lang.Math.cbrt(x),Math.cbrt(x));
            bits(java.lang.Math.ceil(x),Math.ceil(x));
            bits(java.lang.Math.cos(x),Math.cos(x));
            bits(java.lang.Math.cosh(x),Math.cosh(x));
            bits(java.lang.Math.exp(x),Math.exp(x));
            bits(java.lang.Math.expm1(x),Math.expm1(x));
            bits(java.lang.Math.floor(x),Math.floor(x));
            bits(java.lang.Math.log(x),Math.log(x));
            bits(java.lang.Math.log10(x),Math.log10(x));
            bits(java.lang.Math.log1p(x),Math.log1p(x));
            bits(java.lang.Math.nextUp(x),Math.nextUp(x));
            bits(java.lang.Math.rint(x),Math.rint(x));
            bits(java.lang.Math.signum(x),Math.signum(x));
            bits(java.lang.Math.sin(x),Math.sin(x));
            bits(java.lang.Math.sinh(x),Math.sinh(x));
            bits(java.lang.Math.sqrt(x),Math.sqrt(x));
            bits(java.lang.Math.tan(x),Math.tan(x));
            bits(java.lang.Math.tanh(x),Math.tanh(x));
            bits(java.lang.Math.toDegrees(x),Math.toDegrees(x));
            bits(java.lang.Math.toRadians(x),Math.toRadians(x));
            bits(java.lang.Math.ulp(x),Math.ulp(x));
            assertEquals(java.lang.Math.round(x),Math.round(x));
            assertEquals(java.lang.Math.getExponent(x),Math.getExponent(x));
            bits(java.lang.Math.abs(f),Math.abs(f));
            bits(java.lang.Math.nextUp(f),Math.nextUp(f));
            bits(java.lang.Math.signum(f),Math.signum(f));
            bits(java.lang.Math.ulp(f),Math.ulp(f));
            assertEquals(java.lang.Math.round(f),Math.round(f));
            assertEquals(java.lang.Math.getExponent(f),Math.getExponent(f));
            for (int k : new int[]{-1074,-126,0,1,127,1024}) {
                bits(java.lang.Math.scalb(x,k),Math.scalb(x,k));
                bits(java.lang.Math.scalb(f,k),Math.scalb(f,k));
            }
            for (double y : cases) {
                float g = (float)y;
                bits(java.lang.Math.atan2(x,y),Math.atan2(x,y));
                bits(java.lang.Math.copySign(x,y),Math.copySign(x,y));
                bits(java.lang.Math.hypot(x,y),Math.hypot(x,y));
                bits(java.lang.Math.IEEEremainder(x,y),Math.IEEEremainder(x,y));
                bits(java.lang.Math.max(x,y),Math.max(x,y));
                bits(java.lang.Math.min(x,y),Math.min(x,y));
                bits(java.lang.Math.nextAfter(x,y),Math.nextAfter(x,y));
                bits(java.lang.Math.pow(x,y),Math.pow(x,y));
                bits(java.lang.Math.copySign(f,g),Math.copySign(f,g));
                bits(java.lang.Math.min(f,g),Math.min(f,g));
                bits(java.lang.Math.max(f,g),Math.max(f,g));
                bits(java.lang.Math.nextAfter(f,y),Math.nextAfter(f,y));
            }
        }
    }

    @Test void integerCombinations() {
        long[] row = new long[25];
        row[0] = 1;
        long factorial = 1;
        for (int n=0; n<=24; n++) {
            if (n>0) for (int j=n; j>0; j--) row[j] += row[j-1];
            for (int k=0; k<=n; k++) {
                assertEquals((double)row[k],Math.choose(n,k));
                assertEquals(StrictMath.log(row[k]),Math.logChoose(n,k),5e-14);
            }
            if (n<=18) {
                if (n>0) factorial *= n;
                assertEquals((double)factorial,Math.factorial(n));
                assertEquals(StrictMath.log(factorial),Math.logFactorial(n),3e-14);
            }
        }
        assertEquals(0.,Math.choose(2,3));
        assertThrows(IllegalArgumentException.class, () -> Math.logChoose(2,3));
        assertThrows(IllegalArgumentException.class, () -> Math.choose(-1,0));
        assertThrows(IllegalArgumentException.class, () -> Math.factorial(-1));
        assertThrows(IllegalArgumentException.class, () -> Math.logFactorial(-1));
    }

    @Test void powersAndLogistic() {
        for (int i=-16; i<4096; i++)
            assertEquals(i>0 && Integer.bitCount(i)==1,Math.isPower2(i));
        for (int i=-32; i<=32; i++) {
            assertEquals(i,Math.log2(java.lang.Math.scalb(1.,i)),8e-15);
            assertEquals((double)i*i,Math.sqr(i));
            assertEquals(1.,Math.logistic(i)+Math.logistic(-i),3e-16);
        }
        assertEquals(.5,Math.logistic(0.));
        assertEquals(1./2.353853e17,Math.logistic(-41.));
        assertEquals(1.,Math.logistic(41.));
        assertEquals(1.25,Math.round(1.246,2));
        assertEquals(120.,Math.round(123.,-1));
    }
}
