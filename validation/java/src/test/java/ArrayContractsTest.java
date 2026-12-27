import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class ArrayContractsTest {
    @Test void selectionIndices() {
        int[] a={7,-4,2};
        float[] b={7,-4,2};
        double[] c={7,-4,2};
        String[] d={"7","-4","2"};
        int[] index={1,2,1,0};
        assertArrayEquals(new int[]{-4,2,-4,7},Math.slice(a,index));
        assertArrayEquals(new float[]{-4,2,-4,7},Math.slice(b,index));
        assertArrayEquals(new double[]{-4,2,-4,7},Math.slice(c,index));
        assertArrayEquals(new String[]{"-4","2","-4","7"},Math.slice(d,index));
        assertEquals(String[].class,Math.slice(d,new int[0]).getClass());
        assertThrows(IndexOutOfBoundsException.class,()->Math.slice(a,new int[]{-1}));
        assertThrows(IndexOutOfBoundsException.class,()->Math.slice(c,new int[]{3}));
        assertThrows(IndexOutOfBoundsException.class,()->Math.slice(d,new int[]{-1}));
        Math.reverse(a);
        Math.reverse(b);
        Math.reverse(c);
        Math.reverse(d);
        assertArrayEquals(new int[]{2,-4,7},a);
        assertArrayEquals(new float[]{2,-4,7},b);
        assertArrayEquals(new double[]{2,-4,7},c);
        assertArrayEquals(new String[]{"2","-4","7"},d);
        assertArrayEquals(new int[]{1,2,1,0},index);
    }

    @Test void orderStatistics() {
        for (int n=1;n<=6;n++) {
            int count=1;
            for (int j=0;j<n;j++) count*=3;
            for (int code=0;code<count;code++) {
                int[] x=new int[n];
                float[] f=new float[n];
                double[] d=new double[n];
                Integer[] obj=new Integer[n];
                int lo=0,hi=0;
                for (int j=0,k=code;j<n;j++,k/=3) {
                    x[j]=k%3-1;
                    obj[j]=x[j];
                    f[j]=x[j];
                    d[j]=x[j];
                    if (x[j]<x[lo]) lo=j;
                    if (x[j]>x[hi]) hi=j;
                }
                assertEquals(lo,Math.whichMin(x));
                assertEquals(lo,Math.whichMin(f));
                assertEquals(lo,Math.whichMin(d));
                assertEquals(hi,Math.whichMax(x));
                assertEquals(hi,Math.whichMax(f));
                assertEquals(hi,Math.whichMax(d));
                int[] sorted=x.clone();
                Arrays.sort(sorted);
                int l=sorted[n/4],m=sorted[n/2],h=sorted[3*n/4];
                assertEquals(sorted[0],Math.min(x));
                assertEquals(sorted[0],Math.min(f));
                assertEquals(sorted[0],Math.min(d));
                assertEquals(sorted[n-1],Math.max(x));
                assertEquals(sorted[n-1],Math.max(f));
                assertEquals(sorted[n-1],Math.max(d));
                assertEquals(l,Math.q1(x.clone()));
                assertEquals(l,Math.q1(f.clone()));
                assertEquals(l,Math.q1(d.clone()));
                assertEquals(l,Math.q1(obj.clone()));
                assertEquals(m,Math.median(x.clone()));
                assertEquals(m,Math.median(f.clone()));
                assertEquals(m,Math.median(d.clone()));
                assertEquals(m,Math.median(obj.clone()));
                assertEquals(h,Math.q3(x.clone()));
                assertEquals(h,Math.q3(f.clone()));
                assertEquals(h,Math.q3(d.clone()));
                assertEquals(h,Math.q3(obj.clone()));
                if (n==3) {
                    assertEquals(l,Math.min(x[0],x[1],x[2]));
                    assertEquals(l,Math.min(f[0],f[1],f[2]));
                    assertEquals(l,Math.min(d[0],d[1],d[2]));
                    assertEquals(h,Math.max(x[0],x[1],x[2]));
                    assertEquals(h,Math.max(f[0],f[1],f[2]));
                    assertEquals(h,Math.max(d[0],d[1],d[2]));
                }
            }
        }
    }

    @Test void rectangularMatrix() {
        int[][] a={{1,-2,4},{7,-2,-5}};
        double[][] b={{1,-2,4},{7,-2,-5}};
        double[][] t=Math.transpose(b);
        assertEquals(-5,Math.min(a));
        assertEquals(-5.,Math.min(b));
        assertEquals(7,Math.max(a));
        assertEquals(7.,Math.max(b));
        assertArrayEquals(new double[]{1,7},t[0]);
        assertArrayEquals(new double[]{-2,-2},t[1]);
        assertArrayEquals(new double[]{4,-5},t[2]);
        assertArrayEquals(new double[]{-2,-5},Math.rowMin(b));
        assertArrayEquals(new double[]{4,7},Math.rowMax(b));
        assertArrayEquals(new double[]{3,0},Math.rowSums(b));
        assertArrayEquals(new double[]{1,0},Math.rowMeans(b));
        assertArrayEquals(new double[]{1,-2,-5},Math.colMin(b));
        assertArrayEquals(new double[]{7,-2,4},Math.colMax(b));
        assertArrayEquals(new double[]{8,-4,-1},Math.colSums(b));
        assertArrayEquals(new double[]{4,-2,-.5},Math.colMeans(b));
        assertArrayEquals(Math.colMin(b),Math.rowMin(t));
        assertArrayEquals(Math.colMax(b),Math.rowMax(t));
        assertArrayEquals(Math.colSums(b),Math.rowSums(t));
        assertArrayEquals(Math.colMeans(b),Math.rowMeans(t));
        assertEquals(3.,Math.sum(new float[]{1,-2,4}));
        assertEquals(1.,Math.mean(new float[]{1,-2,4}));
        assertEquals(3.,Math.sum(b[0]));
        assertEquals(1.,Math.mean(b[0]));
        t[0][0]=987;
        assertEquals(1.,b[0][0]);
    }

    @Test void booleanReductions() {
        for (int n=0;n<=8;n++) for (int mask=0;mask<(1<<n);mask++) {
            boolean[] b=new boolean[n];
            for (int j=0;j<n;j++) b[j]=(mask & 1<<j)!=0;
            assertEquals(mask!=0,Math.any(b));
            assertEquals(Integer.bitCount(mask)==n,Math.all(b));
        }
    }

    @Test void concavePolygon() {
        double[][] polygon={{0,0},{3,0},{3,1},{1,1},{1,3},{0,3}};
        for (int j=0;j<2;j++) {
            for (int x=-1;x<=3;x++) for (int y=-1;y<=3;y++) {
                boolean inside=x>=0 && y>=0 && x<3 && y<3 && (x==0 || y==0);
                assertEquals(inside,Math.contains(polygon,x+.5,y+.5));
                assertEquals(inside,Math.contains(polygon,new double[]{x+.5,y+.5}));
            }
            Math.reverse(polygon);
        }
        assertFalse(Math.contains(new double[][]{{0,0},{1,1}},.5,.5));
    }
}
