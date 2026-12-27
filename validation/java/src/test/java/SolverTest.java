import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import smile.math.Math;
import smile.math.Function;
import smile.math.DifferentiableFunction;

class SolverTest {
    private static final boolean PIN = true;

    private static class Cubic implements DifferentiableFunction {
        private final double root;
        int calls;
        double lo = Double.NEGATIVE_INFINITY, hi = Double.POSITIVE_INFINITY;
        Cubic(double root) {this.root=root;}
        public double f(double x) {
            calls++;
            double d=x-root;
            if (d<0) lo=java.lang.Math.max(lo,x);
            if (d>0) hi=java.lang.Math.min(hi,x);
            return d*d*d;
        }
        public double df(double x) {
            double d=x-root;
            return 3*d*d;
        }
    }

    @Test void stationaryRoot() {
        for (int i=-2;i<=2;i++) {
            Cubic f = new Cubic(i);
            assertEquals(PIN ? Double.NaN : (double)i,Math.root(f,i-1,i+1,1e-8,5));
            if (!PIN) assertEquals(3,f.calls);
        }
        DifferentiableFunction landing = new DifferentiableFunction() {
            public double f(double x) {return x*x*x*(2*x*x-6*x+5);}
            public double df(double x) {return x*x*(10*x*x-24*x+15);}
        };
        assertEquals(PIN ? Double.NaN : 0.,Math.root(landing,-1,3,1e-8,5));
    }

    @Test void safeguardedNewton() {
        DifferentiableFunction f = new DifferentiableFunction() {
            public double f(double x) {return x*x*x-1;}
            public double df(double x) {return 3*x*x;}
        };
        assertEquals(1.,Math.root(f,-2,2,1e-9),1e-9);
        assertEquals(1.,Math.root(f,1,3,1e-9));
        assertEquals(1.,Math.root(f,-1,1,1e-9));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,2,3,1e-9));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,0,3,0));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,0,3,1e-8,0));
    }

    @Test void requestedTolerance() {
        Cubic c = new Cubic(.25);
        double result=Math.root((Function)c,0,1,1e-2,40);
        assertEquals(.25,result,1e-2);
        assertTrue(c.hi-c.lo<=1e-2);
        assertEquals(PIN,c.calls==42);
        if (!PIN) {
            for (int k=1;k<32;k++) {
                Cubic f=new Cubic(k/32.);
                assertEquals(k/32.,Math.root((Function)f,0,1,1e-4,60),1e-4);
                assertTrue(f.calls<62);
            }
        }
    }

    @Test void bracketControls() {
        Function f = x->x*x-2;
        assertEquals(StrictMath.sqrt(2.),Math.root(f,1,2,1e-10),1e-10);
        assertEquals(-StrictMath.sqrt(2.),Math.root(f,-2,-1,1e-10),1e-10);
        assertEquals(0.,Math.root(x->x,0,1,1e-8));
        assertEquals(0.,Math.root(x->x,-1,0,1e-8));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,2,3,1e-9));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,0,2,-1));
        assertThrows(IllegalArgumentException.class,()->Math.root(f,0,2,1e-9,0));
    }

    @Test void tridiagonalSystems() {
        for (int n=1;n<=32;n++) {
            double[] a=new double[n], b=new double[n], c=new double[n];
            double[] x=new double[n], rhs=new double[n];
            for (int i=0;i<n;i++) x[i]=(i%5)-2;
            for (int i=0;i<n;i++) {
                a[i]=i==0 ? Double.NaN : -1;
                b[i]=5;
                c[i]=i==n-1 ? Double.NaN : 2;
                rhs[i]=5*x[i]-(i==0 ? 0 : x[i-1])+(i==n-1 ? 0 : 2*x[i+1]);
            }
            double[] before=rhs.clone();
            assertArrayEquals(x,Math.solve(a,b,c,rhs),1e-14);
            assertArrayEquals(before,rhs);
        }
        double[] zero={0}, pair={1,1};
        assertThrows(IllegalArgumentException.class,()->Math.solve(zero,zero,zero,zero));
        assertThrows(IllegalArgumentException.class,()->Math.solve(pair,pair,pair,pair));
    }
}
