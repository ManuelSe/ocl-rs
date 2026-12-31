import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.*;

public class MarkerStress {
  public static void main(String[] args) throws Exception {
    var field = MethodWindows.class.getDeclaredField("reached");
    field.setAccessible(true);
    var workers = Executors.newFixedThreadPool(8);
    try {
      MethodWindows.entered(1000);
      for (int round = 0; round < 100; round++) {
        var recording = new AtomicIntegerArray(513);
        field.set(null, recording);
        List<Callable<Boolean>> jobs = new ArrayList<>();
        for (int worker = 0; worker < 8; worker++) {
          int start = worker;
          jobs.add(
              () -> {
                for (int i = 0; i < 10000; i++) {
                  MethodWindows.entered(512);
                  MethodWindows.entered(2 * ((i * 8 + start) % 256));
                }
                return true;
              });
        }
        for (var future : workers.invokeAll(jobs)) if (!future.get()) throw new AssertionError();
        field.set(null, null);
        for (int i = 0; i <= 512; i++)
          if (recording.get(i) != 1 - i % 2) throw new AssertionError(round + ":" + i);
        MethodWindows.entered(1);
        if (recording.get(1) != 0) throw new AssertionError();
      }
    } finally {
      workers.shutdownNow();
    }
    System.out.println("100 windows · 8 workers · 16,000,000 marker calls");
  }
}
