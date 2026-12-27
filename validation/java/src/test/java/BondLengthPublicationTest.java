import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.conf.BondLengthSet;
import java.io.*;
import java.lang.reflect.Method;
import java.net.URL;
import java.net.URLClassLoader;
import java.util.Arrays;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class BondLengthPublicationTest {
  // bondlength-002. Readers queued on the same initial load each rebuild the arrays.
  private static final boolean PIN = true;

  // The class and its unmodified resource are private to this test.
  private static class Tables extends URLClassLoader {
    final Class<?> db;
    final Method find;
    final CountDownLatch pause = new CountDownLatch(1);
    final CountDownLatch resume = new CountDownLatch(1);
    int loads;

    Tables() throws Exception {
      super(
          new URL[] {origin(BondLengthSet.class), origin(Molecule.class)},
          ClassLoader.getPlatformClassLoader());
      db = Class.forName(BondLengthSet.class.getName(), true, this);
      find =
          db.getMethod(
              "getBondIndex",
              int.class,
              boolean.class,
              boolean.class,
              int.class,
              int.class,
              int.class,
              int.class,
              int.class,
              int.class,
              boolean.class);
    }

    static URL origin(Class<?> c) {
      return c.getProtectionDomain().getCodeSource().getLocation();
    }

    int ethane() throws Exception {
      return (int) find.invoke(null, 1, false, false, 6, 6, 0, 0, 1, 1, true);
    }

    @Override
    public InputStream getResourceAsStream(String name) {
      InputStream in = super.getResourceAsStream(name);
      if (!name.equals("resources/cod/bondLengthData.txt") || in == null || ++loads != 2) return in;
      return new FilterInputStream(in) {
        int reads;

        @Override
        public int read(byte[] b, int offset, int length) throws IOException {
          // Hold the second load after its header and first block, well before ethane.
          if (++reads == 2) {
            pause.countDown();
            try {
              if (!resume.await(10, TimeUnit.SECONDS)) throw new IOException("reader timeout");
            } catch (InterruptedException e) {
              throw new IOException(e);
            }
          }
          return super.read(b, offset, length);
        }
      };
    }

    boolean queued(Thread t) {
      return t.getState() == Thread.State.BLOCKED
          && Arrays.stream(t.getStackTrace())
              .anyMatch(
                  f ->
                      f.getClassName().equals(db.getName())
                          && f.getMethodName().equals("initialize"));
    }
  }

  @Test
  void serialLookup() throws Exception {
    try (var t = new Tables()) {
      checkPublished(t);
      checkPublished(t);
      assertEquals(1, t.loads);
    }
  }

  @Test
  void concurrentInitialization() throws Exception {
    try (var t = new Tables()) {
      var a = new FutureTask<Integer>(t::ethane);
      var b = new FutureTask<Integer>(t::ethane);
      Thread one = new Thread(a), two = new Thread(b);
      try {
        synchronized (t.db) {
          one.start();
          two.start();
          long start = System.nanoTime();
          while (!t.queued(one) || !t.queued(two)) {
            assertTrue(System.nanoTime() - start < TimeUnit.SECONDS.toNanos(10));
            Thread.sleep(1);
          }
        }
        long start = System.nanoTime();
        while (t.pause.getCount() > 0 && !(a.isDone() && b.isDone())) {
          assertTrue(System.nanoTime() - start < TimeUnit.SECONDS.toNanos(10));
          Thread.sleep(1);
        }
        assertEquals(PIN ? -1 : 4937, t.ethane());
      } finally {
        t.resume.countDown();
        one.join(10000);
        two.join(10000);
      }
      int first = a.get(1, TimeUnit.SECONDS);
      int second = b.get(1, TimeUnit.SECONDS);
      assertTrue(first == 4937 || PIN && first == -1);
      assertTrue(second == 4937 || PIN && second == -1);
      assertEquals(PIN ? 2 : 1, t.loads);
      checkPublished(t);
    }
  }

  private static void checkPublished(Tables isolated) throws Exception {
    int row = isolated.ethane();
    assertEquals(4937, row);
    assertEquals(row, BondLengthSet.getBondIndex(1, false, false, 6, 6, 0, 0, 1, 1, true));
  }
}
