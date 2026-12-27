import java.lang.management.GarbageCollectorMXBean;
import java.lang.management.ManagementFactory;
import java.io.IOException;
import java.nio.file.NoSuchFileException;
import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.MatrixFunctions;
import com.actelion.research.util.datamodel.DoubleArray;
import static com.actelion.research.calc.MatrixFunctions.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.awt.Point;
import java.io.ByteArrayInputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

class MatrixFunctionsTest {
    private static final boolean PIN = true;
    @TempDir Path dir;

    private static Matrix m(double[]... rows) { return new Matrix(rows); }
    private static double[] r(double... values) { return values; }
    private static void check(Matrix a, double[]... rows) {
        assertEquals(rows.length, a.rows());
        for (int i=0; i<rows.length; i++)
            assertArrayEquals(rows[i], a.getRow(i), 1e-13);
    }

    @Test void rectangles() {
        assertEquals(PIN, isSymmetric(m(r(1,2,3), r(2,4,5))));
        Matrix tall = m(r(1), r(2));
        if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> isSymmetric(tall));
        else assertFalse(isSymmetric(tall));
    }

    @Test void factors() {
        Matrix a = m(r(4,12,-16), r(12,37,-43), r(-16,-43,98));
        assertTrue(isSquare(a));
        assertTrue(isSymmetric(a));
        check(cholesky(a), r(2,0,0), r(6,1,0), r(-8,5,3));
        assertArrayEquals(r(12,-16,-43), upperTriangle(a));
        Matrix b = m(r(0,2),r(1,3));
        assertFalse(isSymmetric(b));
        check(inv(b), r(-1.5,1), r(0.5,0));
        check(b, r(0,2), r(1,3));
        check(m(id(2)), r(1,0), r(0,1));
        assertThrows(RuntimeException.class, () -> cholesky(b));
        assertThrows(RuntimeException.class, () -> cholesky(m(r(1,2))));
        assertThrows(RuntimeException.class, () -> cholesky(m(r(1,1),r(1,1))));
    }

    @Test void negativePivot() {
        for (Matrix a : List.of(m(r(-1)), m(r(1,2),r(2,1)))) {
            if (PIN) assertTrue(Double.isNaN(cholesky(a).get(a.rows()-1,a.rows()-1)));
            else assertEquals("Matrix not positive definite",
                    assertThrows(RuntimeException.class, () -> cholesky(a)).getMessage());
        }
    }

    @Test void nonpositiveMaximum() {
        Matrix a = m(r(0,1));
        assertEquals(PIN ? -1 : 0, calculateMaxSimilarity(a,r(1,0)).getInt());
        assertEquals(0, calculateMaxSimilarity(a,r(1,0),1)[0].getInt());
        Matrix b = m(r(-1,0),r(-2,0));
        assertEquals(PIN ? -1 : 1, calculateMaxSimilarity(b,r(1,0)).getInt());
        assertEquals(-2.0/7, calculateMaxSimilarity(b,r(1,0),1)[0].getDouble());
        assertEquals(PIN ? 0 : -2.0/7, calculateMaxSimilarity(b,m(r(1,0)))[0]);
    }

    @Test void similarity() {
        Matrix a = m(r(3,4,0),r(0,1,0));
        Matrix b = m(r(1,0,0));
        check(calculateSimilarityMatrixRowWise(a,b), r(0.6f),r(0));
        assertEquals(0,calculateMaxSimilarity(a,b.getRow(0)).getInt());
        assertEquals(3.0/23,calculateMaxSimilarity(a,b)[0]);
        assertEquals(2,calculateMaxSimilarity(a,b.getRow(0),5).length);
        assertEquals(-1,calculateMaxSimilarity(new Matrix(0,3),r(1,2,3)).getInt());
        check(getDistanceMatrixTanimotoInv(a,b), r(20.0/23),r(1));
        check(getDistTanimotoInvReduced(b,a), r(20.0/23,1));
        assertEquals(20.0/23,getDistanceTanimotoInv(a,0,b,0),1e-15);
        assertEquals(20.0/23,getDistTanimotoInvReduced(a,0,b,0),1e-15);
        assertEquals(20,getSumSquaredDiff(a,0,b,0));
        assertEquals(22,getTotalSumSquaredDiffRowWise(a,m(r(1,0,0),r(1,0,0))));
    }

    @Test void missingValue() {
        Matrix a = m(r(Double.NaN, 1));
        assertEquals(PIN,isEqualCol(a,0,a,1,0));
        assertEquals(PIN,isEqualCol(a,1,a,0,1));
        assertTrue(isEqualCol(a,0,a,0,0));
    }

    @Test void threshold() {
        Matrix a = m(r(1,2,4),r(2,1,3));
        assertTrue(isEqualCol(a,0,a,1,1));
        assertFalse(isEqualCol(a,0,a,1,0.99));
        assertThrows(RuntimeException.class, () -> isEqualCol(a,0,m(r(1)),0,0));
        assertTrue(MatrixFunctions.equals(3,3));
        assertFalse(MatrixFunctions.equals(3,4));
        check(convert2Binary(a,2),r(0,0,1),r(0,0,1));
        assertEquals(2,countFieldsBiggerThan(a,0,1));
        assertEquals(1,countFieldsBiggerThanThreshColWise(a,2,3));
        check(countFieldsBiggerThanThreshColWise(a,1), r(1,1,2));
    }

    @Test void slices() {
        Matrix a = create(List.of(r(1,2,3), r(4,5,6)));
        Matrix[] rows = split(a,1);
        check(appendRows(rows[0],rows[1]),r(1,2,3),r(4,5,6));
        check(appendRows(List.of(rows[1],rows[0])),r(4,5,6),r(1,2,3));
        assertNull(appendRows(List.of()));
        for (int i=1; i<3; i++) {
            Matrix[] c = splitCol(a,i);
            assertEquals(i,c[0].cols());
            check(appendCols(c[0],c[1]),r(1,2,3),r(4,5,6));
        }
        rows[0].set(0,0,99);
        assertEquals(1,a.get(0,0));
        var list = createIdentifiedObject(a);
        assertEquals(1,list.get(1).getId());
        assertArrayEquals(r(4,5,6),list.get(1).getData());
        DoubleArray da = new DoubleArray(r(9,9,9));
        columnIntoDoubleArray(a,1,da);
        assertEquals(2,da.size());
        assertEquals(5,da.get(1));
    }

    @Test void coordinates() {
        Matrix a = m(r(-1,2,0), r(3,0,4));
        Point p = new Point(1,0), q = new Point(0,1), t = new Point(2,1);
        assertEquals(List.of(p,q,t),getPoints(a));
        assertEquals(List.of(p),getMooreNeighborhood(q,a));
        assertEquals(List.of(p,t),getMooreNeighborhood(q,2,a));
        assertTrue(getMooreNeighborhood(p,0,a).isEmpty());
        check(getDistanceMatrix(List.of(q,t)),r(0,2),r(2,0));
        assertEquals(List.of(t,p),getIndicesUniqueMaxRowWise(a));
        assertEquals(List.of(t,q,p),getIndicesUniqueMaxColumnWise(a));
        check(getRowMinUnique(a),r(-1),r(0));
        check(getScaledByFactor(a,2), r(-1,-1,2,2,0,0),r(-1,-1,2,2,0,0),
                r(3,3,0,0,4,4),r(3,3,0,0,4,4));
    }

    @Test void statistics() {
        Matrix a = m(r(1),r(2),r(3)), b = m(r(2),r(6),r(4));
        assertEquals(1,getCovariance(a,b));
        assertEquals(1,getCovarianceCentered(m(r(-1,0,1)),m(r(-2,2,0))));
        assertEquals(0.5,getCorrPearson(a,b),1e-14);
        assertEquals(0.5,getCorrPearson(appendCols(a,b),0,1),1e-14);
        assertEquals(0.5,getCorrSpearman(a,b),1e-14);
        check(getScaled(appendCols(a,b)),r(-1,-1),r(0,1),r(1,0));
        check(rnorm(3,7,0),r(7),r(7),r(7));
        Matrix random = getRandomMatrix(3,4);
        assertEquals(3,random.rows());
        assertEquals(4,random.cols());
        for (double v : random.toArray()) assertTrue(0<=v && v<1);
    }

    @Test void masks() {
        for (int n : new int[]{31,32,33,64,65}) {
            Matrix a = new Matrix(2,n);
            a.set(1,n-1,-3);
            a.set(0,0,1);
            var mask = getNonZeroCols(a);
            assertEquals(2,mask.getBitsSet());
            for (int j=0; j<n; j++) assertEquals(j==0 || j==n-1,mask.isBitSet(j));
        }
        Matrix a = new Matrix(1,1);
        Vector<Vector<Double>> rows = new Vector<>();
        rows.add(new Vector<>(List.of(1.0,2.0)));
        rows.add(new Vector<>(List.of(3.0,4.0)));
        vecvec2Matrix(rows,a);
        check(a,r(1,2),r(3,4));
        rows.get(0).remove(0);
        assertThrows(RuntimeException.class,() -> vecvec2Matrix(rows,a));
    }

    @Test void files() throws Exception {
        Path path = dir.resolve("m.txt");
        String s = "1 2\n-3 4\n";
        Files.writeString(path,s);
        check(read(path.toFile()),r(1,2),r(-3,4));
        check(read(path.toFile(),true),r(-3,4));
        check(read(s),r(1,2),r(-3,4));
        check(read(new ByteArrayInputStream(s.getBytes())),r(1,2),r(-3,4));
        check(read(new ByteArrayInputStream(s.getBytes()),true),r(-3,4));
        check(readAsLineBase64Encoded(Base64.getEncoder().encodeToString(s.getBytes())),r(1,2),r(-3,4));
        Files.writeString(path,"1,2\n-3,4");
        check(readCSV(path.toFile()),r(1,2),r(-3,4));
        Files.writeString(path,"1,2\n3");
        assertThrows(RuntimeException.class,() -> readCSV(path.toFile()));
        writeQuadraticSymmetricMatrixPairwise(m(r(0,3,5),r(3,0,4),r(5,4,0)),path.toFile());
        assertEquals("0\t1\t3.0\n0\t2\t5.0\n1\t2\t4.0",Files.readString(path));
    }

    @Test void oneCluster() {
        check(getKMeanClusters(m(r(1,2),r(3,4),r(5,6)),1),r(3,4));
    }

    @Test void ragged() throws Exception {
        for (String s : List.of("1 2\n3\n","1 2\n3 4 5\n")) {
            if (PIN) check(read(s),r(1,2),r(3,s.contains("5") ? 4 : 0));
            else assertThrows(IllegalArgumentException.class,() -> read(s));
        }
    }

    @Test void integerForms() {
        for (int a=1; a<=5; a++) for (int b=-5; b<=5; b++) for (int c=1; c<=5; c++) {
            Matrix matrix = m(r(a,b),r(b,c));
            int det = a*c-b*b;
            if (det > 0) {
                Matrix l = cholesky(matrix);
                double x=l.get(0,0), y=l.get(1,0), z=l.get(1,1);
                assertEquals(a,x*x,1e-14);
                assertEquals(b,x*y,1e-14);
                assertEquals(c,y*y+z*z,1e-14);
                assertTrue(x>0 && z>0);
                assertEquals(0,l.get(0,1));
                check(inv(matrix),r((double)c/det,-(double)b/det),r(-(double)b/det,(double)a/det));
            } else if (det < 0) {
                if (PIN) assertTrue(Double.isNaN(cholesky(matrix).get(1,1)));
                else assertThrows(RuntimeException.class,() -> cholesky(matrix));
            }
        }
    }

    @Test void signedRows() {
        for (int i=-3; i<=3; i++) for (int j=-3; j<=3; j++) {
            Matrix a = m(r(i,1), r(j,-1));
            double first = (double)i/(i*i+2-i);
            double second = (double)j/(j*j+2-j);
            double best = Math.max(first,second);
            var result = calculateMaxSimilarity(a,r(1,0));
            boolean absent = PIN && best<=0;
            assertEquals(absent ? -1 : first>=second ? 0 : 1,result.getInt());
            assertEquals(absent ? 0 : best,result.getDouble());
            assertEquals(best,calculateMaxSimilarity(a,r(1,0),1)[0].getDouble());
        }
    }
  private static boolean open(Path path) throws IOException {
    try (var entries = Files.list(Path.of("/proc/self/fd"))) {
      Path actual = path.toRealPath();
      for (var fd : entries.toList()) {
        try {
          if (Files.readSymbolicLink(fd).equals(actual)) return true;
        } catch (NoSuchFileException closed) {
          // A different file descriptor may have been closed since the listing.
        }
      }
    }
    return false;
  }
  private static long collections() {
    return ManagementFactory.getGarbageCollectorMXBeans().stream()
        .mapToLong(GarbageCollectorMXBean::getCollectionCount)
        .sum();
  }
    @Test void csvLifetime() throws Exception {
        for (int i=0; i<5; i++) {
            Path ok=dir.resolve("ok"+i), bad=dir.resolve("bad"+i);
            Files.writeString(ok,"1,2");
            Files.writeString(bad,"1,2\n3");
            long before=collections();
            check(readCSV(ok.toFile()),r(1,2));
            assertThrows(RuntimeException.class, () -> readCSV(bad.toFile()));
            if (!Files.isDirectory(Path.of("/proc/self/fd"))) return;
            boolean first=open(ok), second=open(bad);
            if (PIN && before!=collections()) continue;
            assertEquals(PIN,first);
            assertEquals(PIN,second);
            return;
        }
        fail("No descriptor observation without intervening garbage collection");
    }

    @Test void oneClusterNeedsUpdate() {
        // Neither candidate starting row equals the unique one-cluster mean.
        check(getKMeanClusters(m(r(1,2),r(5,6)),1),r(3,4));
    }
}
