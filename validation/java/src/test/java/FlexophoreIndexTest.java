import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.DistHist;
import com.actelion.research.chem.descriptor.flexophore.MDHIndexTables;
import org.junit.jupiter.api.Test;

class FlexophoreIndexTest {
  private static final boolean PIN = true;

  @Test void emptyCopy() {
    for (DistHist source : new DistHist[]{new DistHist(), new DistHist(0)}) {
      source.setIdentifier(37);
      if (PIN) {
        assertThrows(NullPointerException.class, () -> new DistHist(source));
      } else {
        DistHist copy = new DistHist(source);
        assertEquals(37, copy.getIdentifier());
        assertEquals(0, copy.getNumPPNodes());
        assertEquals(0, copy.getDistHists().length);
        assertNotSame(source.getDistHists(), copy.getDistHists());
      }
    }
  }

  @Test void copyStorage() {
    DistHist target = new DistHist();
    for (int size : new int[]{0, 1, 2, 5, 5, 2, 1, 0}) {
      DistHist source = new DistHist(size);
      source.setIdentifier(size + 13);
      byte[] before = target.getDistHists();
      int oldSize = target.getNumPPNodes();
      if (size >= 2) source.getDistHists()[0] = 9;
      source.copy(target);
      if (oldSize == size) assertSame(before, target.getDistHists());
      assertNotSame(target.getDistHists(), source.getDistHists());
      assertArrayEquals(source.getDistHists(), target.getDistHists());
      assertEquals(size + 13, target.getIdentifier());
      assertEquals(size, target.getNumPPNodes());
      if (size == 0) continue;
      DistHist clone = new DistHist(source);
      assertNotSame(source.getDistHists(), clone.getDistHists());
      assertEquals(size + 13, clone.getIdentifier());
      source.copy(source);
      if (size >= 2) source.getDistHists()[0] = 3;
      assertArrayEquals(target.getDistHists(), clone.getDistHists());
      if (size >= 2) assertEquals(9, clone.getDistHists()[0]);
    }
  }

  @Test void completeGraphs() {
    MDHIndexTables tables = MDHIndexTables.getInstance();
    for (int n : new int[]{0, 1}) {
      assertNull(tables.getAtomPairsBondsTable(n));
      assertNull(tables.getConnectionTable(n));
    }
    for (int n : new int[]{-1, 51}) {
      assertThrows(IndexOutOfBoundsException.class, () -> tables.getAtomPairsBondsTable(n));
      assertThrows(IndexOutOfBoundsException.class, () -> tables.getConnectionTable(n));
    }
    for (int n = 2; n <= 50; n++) {
      int[][] ends = tables.getAtomPairsBondsTable(n);
      int[][] incident = tables.getConnectionTable(n);
      DistHist hist = new DistHist(n);
      int edges = n * (n - 1) / 2;
      assertEquals(edges, hist.getBonds());
      assertEquals(80 * edges, hist.getDistHists().length);
      assertEquals(2, ends.length);
      assertEquals(edges, ends[0].length);
      assertEquals(edges, ends[1].length);
      assertEquals(n, incident.length);
      for (int u = 0; u < n; u++) {
        assertEquals(n - 1, incident[u].length);
        for (int v = 0; v < n; v++) {
          if (u == v) continue;
          int a = Math.min(u, v), b = Math.max(u, v);
          // Subtract the complete suffix graph, then skip earlier neighbours.
          int rank = edges - (n - a) * (n - a - 1) / 2 + b - a - 1;
          assertEquals(a, ends[0][rank]);
          assertEquals(b, ends[1][rank]);
          assertEquals(rank, incident[u][v < u ? v : v - 1]);
          assertEquals(rank, DistHist.getIndex(u, v, n));
          assertEquals(80 * rank, hist.getIndexPosStartForDistHist(u, v));
          if (u < v) {
            byte[] bins = new byte[80];
            bins[0] = (byte) (u + 1);
            bins[79] = (byte) (v + 1);
            hist.setDistHist(v, u, bins);
            bins[0] = 0;
          }
        }
      }
      for (int k = 0; k < edges; k++) {
        int u = ends[0][k], v = ends[1][k];
        byte[] bins = new byte[80];
        bins[0] = (byte) (u + 1);
        bins[79] = (byte) (v + 1);
        assertArrayEquals(bins, hist.getDistHist(u, v));
        byte[] buffer = new byte[80];
        assertSame(buffer, hist.getDistHist(v, u, buffer));
        assertArrayEquals(bins, buffer);
      }
    }
  }
}
