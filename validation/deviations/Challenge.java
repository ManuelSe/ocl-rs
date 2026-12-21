import com.google.gson.Gson;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.TreeMap;
import org.junit.platform.engine.TestExecutionResult;
import org.junit.platform.engine.discovery.DiscoverySelectors;
import org.junit.platform.engine.support.descriptor.MethodSource;
import org.junit.platform.launcher.TestExecutionListener;
import org.junit.platform.launcher.TestIdentifier;
import org.junit.platform.launcher.core.LauncherDiscoveryRequestBuilder;
import org.junit.platform.launcher.core.LauncherFactory;
import org.junit.platform.launcher.listeners.SummaryGeneratingListener;

/** Run proposed expectations separately from the characterization suite. */
public class Challenge implements TestExecutionListener {
  private record Event(TestIdentifier test, TestExecutionResult result) {}

  private final ArrayList<Event> events = new ArrayList<>();

  @Override
  public synchronized void executionFinished(TestIdentifier test, TestExecutionResult result) {
    if (test.isTest()) events.add(new Event(test, result));
  }

  private static String outcome(Event event, MethodSource method) {
    var result = event.result();
    if (result.getStatus() == TestExecutionResult.Status.SUCCESSFUL) return "pass";
    if (result.getStatus() != TestExecutionResult.Status.FAILED)
      throw new AssertionError(event.test());
    Throwable cause = result.getThrowable().orElseThrow();
    for (var frame : cause.getStackTrace()) {
      if (frame.getClassName().equals(method.getClassName()))
        return cause.getClass().getName() + " " + frame.getMethodName() + ":" + frame.getLineNumber();
    }
    throw new AssertionError(method.toString(), cause);
  }

  public static void main(String[] args) throws Exception {
    var request = LauncherDiscoveryRequestBuilder.request();
    var names = Files.readAllLines(Path.of(args[0]));
    for (String test : names) {
      int split = test.lastIndexOf('.');
      request.selectors(DiscoverySelectors.selectMethod(
          test.substring(0, split), test.substring(split + 1)));
    }
    var listener = new Challenge();
    var counts = new SummaryGeneratingListener();
    LauncherFactory.create().execute(request.build(), listener, counts);
    var summary = counts.getSummary();
    if (summary.getTestsFoundCount() != names.size()
        || summary.getTestsSkippedCount() + summary.getTestsAbortedCount() != 0
        || summary.getContainersFailedCount() + summary.getContainersAbortedCount() != 0)
      throw new AssertionError("Incomplete comparison");
    var outcomes = new TreeMap<String, String>();
    for (var event : listener.events) {
      var method = (MethodSource) event.test().getSource().orElseThrow();
      String key = method.getClassName() + "." + method.getMethodName();
      if (outcomes.put(key, outcome(event, method)) != null) throw new AssertionError(key);
    }
    Collections.sort(names);
    if (!names.equals(new ArrayList<>(outcomes.keySet()))) throw new AssertionError("Case mismatch");
    Files.writeString(Path.of(args[1]), new Gson().toJson(outcomes));
  }
}
