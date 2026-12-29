import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;
import java.util.jar.JarFile;
import org.jacoco.cli.internal.core.analysis.*;
import org.jacoco.cli.internal.core.tools.ExecFileLoader;
import org.junit.platform.engine.support.descriptor.MethodSource;
import org.junit.platform.launcher.*;
import org.junit.platform.launcher.core.*;
import org.junit.platform.launcher.listeners.SummaryGeneratingListener;

/** Observe only code in child JVMs. Each test can produce several sessions. */
class ForkWindows implements TestExecutionListener {
  static final String KEY = "ocl.test.child.session";
  final Set<String> seen = new TreeSet<>();
  final Path folder;

  ForkWindows(Path folder) {
    this.folder = folder;
  }

  public void executionStarted(TestIdentifier test) {
    if (!test.isTest()) return;
    var method = (MethodSource) test.getSource().orElseThrow();
    String id = method.getClassName() + "." + method.getMethodName();
    if (System.getProperty(KEY) != null || !seen.add(id)) throw new IllegalStateException(id);
    System.setProperty(KEY, folder.resolve(id).toString());
  }

  public void executionFinished(
      TestIdentifier test, org.junit.platform.engine.TestExecutionResult result) {
    if (test.isTest()) System.clearProperty(KEY);
  }

  record Session(String test, String owner, Set<String> hits) {}

  public static void main(String[] args) throws Exception {
    var request = LauncherDiscoveryRequestBuilder.request();
    var names = Files.readAllLines(Path.of(args[0]));
    for (String name : names)
      request.selectors(
          org.junit.platform.engine.discovery.DiscoverySelectors.selectMethod(
              name.replace('.', '#')));
    var listener = new SummaryGeneratingListener();
    var folder = Files.createDirectory(Path.of(args[1]));
    var observer = new ForkWindows(folder);
    LauncherFactory.create().execute(request.build(), observer, listener);
    var result = listener.getSummary();
    if (result.getTestsSucceededCount() != names.size()
        || result.getTotalFailureCount() != 0
        || !new TreeSet<>(names).equals(observer.seen)) {
      result.printFailuresTo(new java.io.PrintWriter(System.err, true));
      throw new IllegalStateException("incomplete run");
    }
    List<Session> sessions = new ArrayList<>();
    var targets = Files.readAllLines(Path.of(args[3]));
    try (var jar = new JarFile(args[2]);
        var files = Files.list(folder)) {
      for (var file : files.toList()) {
        String[] keys = file.getFileName().toString().split("!");
        if (keys.length != 3 || !observer.seen.contains(keys[0]))
          throw new IllegalArgumentException("unknown child");
        var loader = new ExecFileLoader();
        loader.load(file.toFile());
        if (loader.getSessionInfoStore().getInfos().size() != 1)
          throw new IllegalStateException("session count");
        var builder = new CoverageBuilder();
        var analyzer = new Analyzer(loader.getExecutionDataStore(), builder);
        for (String name : targets)
          try (var in = jar.getInputStream(jar.getJarEntry(name.replace('.', '/') + ".class"))) {
            analyzer.analyzeClass(in, name);
          }
        if (!builder.getNoMatchClasses().isEmpty())
          throw new IllegalStateException("class mismatch");
        Set<String> hits = new TreeSet<>();
        for (var cls : builder.getClasses())
          for (var method : cls.getMethods())
            if (method.getMethodCounter().getCoveredCount() > 0)
              hits.add(cls.getName().replace('/', '.') + "#" + method.getName() + method.getDesc());
        sessions.add(new Session(keys[0], keys[1], hits));
      }
    }
    Files.writeString(Path.of(args[4]), new Gson().toJson(sessions));
  }
}
