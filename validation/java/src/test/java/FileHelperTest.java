import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.FileHelper;
import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FileHelperTest {
  @TempDir Path dir;

  @Test
  void completedLookup() throws Exception {
    Path file = dir.resolve("input.sdf");
    assertFalse(FileHelper.fileExists(file.toFile(), 5000));
    Files.createFile(file);
    assertTrue(FileHelper.fileExists(file.toFile(), 5000));
    assertTrue(FileHelper.fileExists(file.toFile()));
  }

  @Test
  void pendingLookupTimesOut() throws Exception {
    // Model an unavailable share. Keep the worker pending until the caller returns,
    // so even a very fast local disk exercises the polling and timeout paths.
    var release = new CountDownLatch(1);
    var result = new CompletableFuture<Boolean>();
    File pending =
        new File("pending.sdf") {
          @Override
          public boolean exists() {
            try {
              boolean available = release.await(10, TimeUnit.SECONDS);
              result.complete(available);
              return available;
            } catch (InterruptedException e) {
              Thread.currentThread().interrupt();
              result.completeExceptionally(e);
              return false;
            }
          }
        };
    try {
      assertFalse(FileHelper.fileExists(pending, 250));
      assertFalse(result.isDone());
    } finally {
      release.countDown();
    }
    assertTrue(result.get(10, TimeUnit.SECONDS));
  }
}
