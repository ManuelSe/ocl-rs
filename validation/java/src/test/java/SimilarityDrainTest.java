import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.SimilarityMulticore;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.util.Pipeline;
import com.actelion.research.util.datamodel.*;
import java.awt.Point;
import java.util.List;
import java.util.concurrent.*;
import java.util.concurrent.atomic.*;
import org.junit.jupiter.api.Test;

class SimilarityDrainTest {
  // Both workers saw the final item before either could take it.
  private static class LastItem extends Pipeline<Point> {
    final CyclicBarrier start = new CyclicBarrier(2);
    final AtomicReference<Throwable> failure = new AtomicReference<>();
    final AtomicInteger empty = new AtomicInteger();

    @Override
    public Point pollData() {
      try {
        start.await(10, TimeUnit.SECONDS);
      } catch (Exception e) {
        failure.compareAndSet(null, e);
      }
      Point item = super.pollData();
      if (item == null) empty.incrementAndGet();
      return item;
    }
  }

  @Test
  void lastItem() throws Exception {
    var engine = new SimilarityMulticore<>(new SimilarityCalculatorDoubleArray(), 2);
    var field = SimilarityMulticore.class.getDeclaredField("queueIndices");
    field.setAccessible(true);
    var queue = new LastItem();
    field.set(engine, queue);
    for (int pass = 0; pass < 3; pass++) {
      var left = new IdentifiedObject<>(new double[]{1, 0}, 17);
      var right = new IdentifiedObject<>(new double[]{3, 4}, 42);
      engine.run(left, List.of(right));
      assertNull(queue.failure.get());
      assertEquals(pass + 1, queue.empty.get());
      assertTrue(queue.wereAllDataFetched());
      assertEquals(1, engine.getCalculatedSimilarityValues());
      assertEquals((double) 0.6f, engine.getSimilarityMatrix().get(0, 0));
      var result = engine.getNextResult();
      assertEquals(17, result.x);
      assertEquals(42, result.y);
      assertEquals((double) 0.6f, result.getScore());
      assertNull(engine.getNextResult());
    }
  }
}
