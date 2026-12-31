import com.google.gson.Gson;
import java.io.ByteArrayInputStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.jar.JarFile;
import org.jacoco.agent.rt.RT;
import org.jacoco.cli.internal.core.analysis.*;
import org.jacoco.cli.internal.core.tools.ExecFileLoader;
import org.junit.platform.engine.support.descriptor.MethodSource;
import org.junit.platform.launcher.*;
import org.junit.platform.launcher.core.*;
import org.junit.platform.launcher.listeners.SummaryGeneratingListener;

/** Reset JaCoCo between tests, analyze only classes targeted by the current test. */
public class MethodWindows implements TestExecutionListener {
  // Diagnostic pass only. Instrument temporary copies, leaving the pinned JAR untouched.
  private static final List<String> symbols = new ArrayList<>();
  private static volatile AtomicIntegerArray reached;
  private static boolean direct;

  public static void entered(int key) {
    // Several threads may hit the same method. Repeated hits need only a read.
    var window = reached;
    if (window != null && window.get(key) == 0) window.set(key, 1);
  }

  void prepare(Path output) throws Exception {
    for (var entry : bytecode.entrySet()) {
      var reader = new org.objectweb.asm.ClassReader(entry.getValue());
      var writer = new org.objectweb.asm.ClassWriter(reader, org.objectweb.asm.ClassWriter.COMPUTE_MAXS);
      reader.accept(new org.objectweb.asm.ClassVisitor(org.objectweb.asm.Opcodes.ASM9, writer) {
        @Override public org.objectweb.asm.MethodVisitor visitMethod(
            int flags, String method, String desc, String sig, String[] exceptions) {
          var original = super.visitMethod(flags, method, desc, sig, exceptions);
          return new org.objectweb.asm.MethodVisitor(org.objectweb.asm.Opcodes.ASM9, original) {
            @Override public void visitCode() {
              super.visitCode();
              mv.visitLdcInsn(symbols.size());
              symbols.add(entry.getKey() + "#" + method + desc);
              mv.visitMethodInsn(org.objectweb.asm.Opcodes.INVOKESTATIC, "MethodWindows",
                  "entered", "(I)V", false);
            }
          };
        }
      }, 0);
      Path file = output.resolve(entry.getKey().replace('.', '/') + ".class");
      Files.createDirectories(file.getParent());
      Files.write(file, writer.toByteArray());
    }
  }

  final Map<String, byte[]> bytecode = new HashMap<>();
  final Map<String, Set<String>> owners = new TreeMap<>();
  final Map<String, Set<String>> hits = new LinkedHashMap<>();
  Exception error;
  String active;
  private static final String childFile = System.getProperty("ocl.test.coverage.file");
  private final Set<String> forks = new TreeSet<>();

  MethodWindows(Path plan, Path jar) throws Exception {
    try (var archive = new JarFile(jar.toFile())) {
      for (String row : Files.readAllLines(plan)) {
        String[] parts = row.split("\t");
        String owner = parts[1];
        owners.computeIfAbsent(parts[0], k -> new TreeSet<>()).add(owner);
        if (bytecode.containsKey(owner)) continue;
        String path = owner.replace('.', '/') + ".class";
        try (var input = archive.getInputStream(archive.getJarEntry(path))) {
          bytecode.put(owner, input.readAllBytes());
        }
      }
    }
  }

  private String name(TestIdentifier test) {
    var method = (MethodSource)test.getSource().orElseThrow();
    return method.getClassName() + "." + method.getMethodName();
  }

  public void executionStarted(TestIdentifier test) {
    if (!test.isTest()) return;
    if (active != null) error = new IllegalStateException("overlapping tests");
    if (childFile != null && Path.of(childFile).toFile().length() > 0)
      error = new IllegalStateException("orphan child coverage before " + name(test));
    active = name(test);
    if (direct) {
      reached = new AtomicIntegerArray(symbols.size());
    } else RT.getAgent().reset();
  }

  public void executionFinished(TestIdentifier test, org.junit.platform.engine.TestExecutionResult result) {
    if (!test.isTest()) return;
    try {
      if (!name(test).equals(active) || hits.containsKey(active))
        throw new IllegalStateException("unexpected window");
      if (direct) {
        var window = reached;
        reached = null;
        var methods = new TreeSet<String>();
        for (int i = 0; i < window.length(); i++)
          if (window.get(i) != 0) methods.add(symbols.get(i));
        hits.put(active, methods);
        active = null;
        return;
      }
      var loader = new ExecFileLoader();
      loader.load(new ByteArrayInputStream(RT.getAgent().getExecutionData(true)));
      if (childFile != null) {
        Path raw = Path.of(childFile);
        if (Files.exists(raw) && Files.size(raw) > 0) {
          loader.load(raw.toFile());
          Files.delete(raw);
          forks.add(active);
        }
      }
      var builder = new CoverageBuilder();
      var analyzer = new Analyzer(loader.getExecutionDataStore(), builder);
      for (String owner : owners.get(active))
        analyzer.analyzeClass(bytecode.get(owner), owner);
      if (!builder.getNoMatchClasses().isEmpty()) throw new IllegalStateException("class mismatch");
      Set<String> entered = new TreeSet<>();
      for (var cls : builder.getClasses())
        for (var method : cls.getMethods())
          if (method.getMethodCounter().getCoveredCount() > 0)
            entered.add(cls.getName().replace('/', '.') + "#" + method.getName() + method.getDesc());
      hits.put(active, entered);
      active = null;
    } catch (Exception ex) {
      error = ex;
    }
  }

  public static void main(String[] args) throws Exception {
    var observer = new MethodWindows(Path.of(args[0]), Path.of(args[1]));
    direct = args.length == 5;
    if (direct) observer.prepare(Path.of(args[4]));
    var request = LauncherDiscoveryRequestBuilder.request()
        .configurationParameter("junit.jupiter.execution.parallel.enabled", "false");
    var names = new ArrayList<>(observer.owners.keySet());
    if (args[3].equals("reverse")) Collections.reverse(names);
    for (String key : names)
      request.selectors(org.junit.platform.engine.discovery.DiscoverySelectors.selectMethod(
          key.replace('.', '#')));
    var listener = new SummaryGeneratingListener();
    LauncherFactory.create().execute(request.build(), observer, listener);
    if (observer.error != null) throw observer.error;
    var result = listener.getSummary();
    if (!observer.hits.keySet().equals(observer.owners.keySet())
        || result.getTestsSucceededCount() != names.size() || result.getTotalFailureCount() != 0
        || result.getTestsSkippedCount() != 0 || result.getTestsAbortedCount() != 0) {
      var pw = new java.io.PrintWriter(System.err, true);
      result.printFailuresTo(pw);
      pw.flush();
      names.removeAll(observer.hits.keySet());
      System.err.println("Missing selected roots " + names);
      throw new IllegalStateException("incomplete run");
    }
    if (childFile != null) {
      if (Path.of(childFile).toFile().length() > 0) throw new IllegalStateException("late child coverage");
      Files.writeString(Path.of(args[2] + ".children"), new Gson().toJson(observer.forks));
    }
    Files.writeString(Path.of(args[2]), new Gson().toJson(observer.hits));
  }
}
