import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;
import smile.math.SparseArray;

class DivergenceTest {
    private static final boolean PIN = true;
    private static final double INF = Double.POSITIVE_INFINITY;
    private static final double LN2 = StrictMath.log(2.);
    private static final double EPS = 2e-15;

    private static SparseArray sparse(double... data) {
        SparseArray s = new SparseArray();
        for (int i=0;i<data.length;i++) s.append(i,data[i]);
        return s;
    }

    private static void kl(double expected, double[] p, double[] q) {
        SparseArray x = sparse(p), y = sparse(q);
        assertEquals(expected,Math.KullbackLeiblerDivergence(p,q),EPS);
        assertEquals(expected,Math.KullbackLeiblerDivergence(x,y),EPS);
        assertEquals(expected,Math.KullbackLeiblerDivergence(x,q),EPS);
        assertEquals(expected,Math.KullbackLeiblerDivergence(p,y),EPS);
    }

    private static void js(double expected, double[] p, double[] q) {
        SparseArray x = sparse(p), y = sparse(q);
        assertEquals(expected,Math.JensenShannonDivergence(p,q),EPS);
        assertEquals(expected,Math.JensenShannonDivergence(x,y),EPS);
        assertEquals(expected,Math.JensenShannonDivergence(x,q),EPS);
        assertEquals(expected,Math.JensenShannonDivergence(p,y),EPS);
    }

    private static double[] support(int mask) {
        double[] a = new double[5];
        for (int i=0;i<5;i++) if ((mask & 1<<i)!=0) a[i]=1./Integer.bitCount(mask);
        return a;
    }

    @Test void missingSupport() {
        double[] p = {.5,.5}, q = {1,0};
        assertEquals(PIN ? -.5*LN2 : INF,Math.KullbackLeiblerDivergence(p,q),EPS);
        assertEquals(PIN ? -.5*LN2 : INF,Math.KullbackLeiblerDivergence(sparse(p),sparse(q)),EPS);
        assertEquals(PIN ? -.5*LN2 : INF,Math.KullbackLeiblerDivergence(sparse(p),q),EPS);
        assertEquals(PIN ? LN2 : INF,Math.KullbackLeiblerDivergence(p,sparse(q)),EPS);
        if (!PIN) {
            for (int u=1;u<32;u++) for (int v=1;v<32;v++) {
                double expected = (u & ~v)!=0 ? INF :
                        StrictMath.log((double)Integer.bitCount(v)/Integer.bitCount(u));
                kl(expected,support(u),support(v));
            }
        }
    }

    @Test void asymmetricOrder() {
        double[] p = {.5,.5}, q = {.75,.25};
        double f = .5*StrictMath.log(4./3.);
        double r = .75*StrictMath.log(1.5)-.25*LN2;
        assertNotEquals(f,r,1e-3);
        assertEquals(f,Math.KullbackLeiblerDivergence(p,q),EPS);
        assertEquals(r,Math.KullbackLeiblerDivergence(q,p),EPS);
        assertEquals(PIN ? r : f,Math.KullbackLeiblerDivergence(p,sparse(q)),EPS);
        assertEquals(PIN ? f : r,Math.KullbackLeiblerDivergence(q,sparse(p)),EPS);
    }

    @Test void smallDenominator() {
        double[] p = {1,0}, q = {Double.MIN_VALUE,1};
        double expected = 1074*LN2;
        assertEquals(PIN ? INF : expected,Math.KullbackLeiblerDivergence(p,q),1e-12);
        if (!PIN) kl(-StrictMath.log(Double.MIN_VALUE),p,q);
    }

    @Test void klControls() {
        kl(0.,new double[]{.25,0,.75},new double[]{.25,0,.75});
        kl(INF,new double[]{1,0},new double[]{0,1});
        kl(.5*StrictMath.log(3.),new double[]{.75,.25},new double[]{.25,.75});
        assertThrows(IllegalArgumentException.class,()->Math.KullbackLeiblerDivergence(sparse(),sparse(1)));
        assertThrows(IllegalArgumentException.class,()->Math.KullbackLeiblerDivergence(sparse(1),sparse()));
        assertThrows(IllegalArgumentException.class,()->Math.KullbackLeiblerDivergence(sparse(),new double[]{1}));
        assertThrows(IllegalArgumentException.class,()->Math.KullbackLeiblerDivergence(new double[]{1},sparse()));
    }

    private static double entropy(double[] p) {
        double h=0;
        for (double x:p) if (x>0) h-=x*StrictMath.log(x);
        return h;
    }

    @Test void missingMass() {
        double[] p = {1,0}, q = {0,1};
        assertEquals(LN2,Math.JensenShannonDivergence(p,q),EPS);
        assertEquals(PIN ? .5*LN2 : LN2,Math.JensenShannonDivergence(sparse(p),sparse(q)),EPS);
        assertEquals(PIN ? .5*LN2 : LN2,Math.JensenShannonDivergence(p,sparse(q)),EPS);
        assertEquals(PIN ? .5*LN2 : LN2,Math.JensenShannonDivergence(sparse(p),q),EPS);
        if (!PIN) {
            for (int u=1;u<32;u++) for (int v=1;v<32;v++) {
                double[] x=support(u), y=support(v), m=new double[5];
                for (int i=0;i<m.length;i++) m[i]=.5*(x[i]+y[i]);
                js(entropy(m)-.5*(entropy(x)+entropy(y)),x,y);
            }
        }
    }

    @Test void jsControls() {
        js(0.,new double[]{.25,0,.75},new double[]{.25,0,.75});
        js(.75*StrictMath.log(1.5)-.25*LN2,new double[]{.75,.25},new double[]{.25,.75});
        assertEquals(0.,Math.JensenShannonDivergence(new double[]{1,Double.MIN_VALUE},new double[]{1,0}),EPS);
        assertThrows(IllegalArgumentException.class,()->Math.JensenShannonDivergence(sparse(),sparse(1)));
        assertThrows(IllegalArgumentException.class,()->Math.JensenShannonDivergence(sparse(1),sparse()));
        assertThrows(IllegalArgumentException.class,()->Math.JensenShannonDivergence(sparse(),new double[]{1}));
        assertThrows(IllegalArgumentException.class,()->Math.JensenShannonDivergence(new double[]{1},sparse()));
    }
}
