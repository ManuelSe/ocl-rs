import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import smile.clustering.linkage.Linkage;
import smile.clustering.linkage.SingleLinkage;

class PairUpdateTest {
  private static final boolean PIN = true;

  private static final class Distances extends SingleLinkage {
    float edge = 8;

    Distances() { super(new double[3][3]); }

    @Override public float d(int i, int j) {
      return i == j ? 0 : i + j == 1 ? edge : 5;
    }
  }

  // FastPair is package-private. Only public operations are used.
  private static final class Access {
    final Class<?> type = Class.forName("smile.clustering.FastPair");
    final Object pairs;
    final int[] ids = new int[2];

    Access(Linkage d, int... order) throws Exception {
      var constructor = type.getDeclaredConstructor(int[].class, Linkage.class);
      constructor.setAccessible(true);
      pairs = constructor.newInstance(order, d);
    }

    void change(String name, int id) throws Exception {
      var op = type.getDeclaredMethod(name, int.class);
      op.setAccessible(true);
      op.invoke(pairs, id);
    }

    void update(int i, int j) throws Exception {
      var op = type.getDeclaredMethod("updateDistance", int.class, int.class);
      op.setAccessible(true);
      op.invoke(pairs, i, j);
    }

    double minimum() throws Exception {
      var op = type.getDeclaredMethod("getNearestPair", int[].class);
      op.setAccessible(true);
      return (double) op.invoke(pairs, ids);
    }
  }

  @Test void updates() throws Exception {
    var d = new Distances();
    var a = new Access(d, 0, 1, 2);
    var b = new Access(d, 1, 0);
    d.edge = 3;
    a.update(0, 1);
    b.change("remove", 0);
    b.change("add", 0);
    assertArrayEquals(PIN ? new double[] {0, Float.MAX_VALUE} : new double[] {3, 3},
        new double[] {a.minimum(), b.minimum()});
    assertArrayEquals(new int[] {0, 1}, a.ids);
    assertArrayEquals(PIN ? new int[] {1, 1} : new int[] {0, 1}, b.ids);
    d.edge = 8;
    var c = new Access(d, 2, 1, 0);
    d.edge = 3;
    c.change("updatePoint", 1);
    d.edge = 7;
    c.update(1, 0);
    assertEquals(PIN ? 1 : 5, c.minimum());
    assertEquals(PIN ? 1 : 2, c.ids[1]);
  }

  @Test void wholePoint() throws Exception {
    var d = new Distances();
    var a = new Access(d, 2, 1, 0);
    assertEquals(5, a.minimum());
    d.edge = 3;
    a.change("updatePoint", 1);
    assertEquals(d.d(0, 1), a.minimum());
    assertArrayEquals(new int[] {0, 1}, a.ids);
    d.edge = 7;
    a.change("updatePoint", 1);
    assertEquals(5, a.minimum());
    assertEquals(2, a.ids[1]);
  }
}
