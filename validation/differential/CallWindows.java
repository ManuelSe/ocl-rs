import static org.objectweb.asm.Opcodes.*;

import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;
import org.junit.platform.engine.support.descriptor.MethodSource;
import org.junit.platform.launcher.*;
import org.junit.platform.launcher.core.*;
import org.junit.platform.launcher.listeners.SummaryGeneratingListener;
import org.objectweb.asm.*;

/** Observe launch-thread call instructions in a temporary copy of the tests. */
public class CallWindows implements TestExecutionListener {
  private static final Map<String, Map<String, Set<String>>> records = new TreeMap<>();
  private static final Set<String> candidates = new TreeSet<>();
  private static final Set<String> references = new TreeSet<>();
  private static final Set<String> owners = new HashSet<>();
  private static final Map<String, String> labels = new HashMap<>();

  @Override
  public void executionStarted(TestIdentifier test) {
    if (!test.isTest()) return;
    var source = (MethodSource) test.getSource().orElseThrow();
    String name = source.getClassName() + "." + source.getMethodName();
    var hits = new TreeMap<String, Set<String>>();
    if (CallLog.active.get() != null || records.putIfAbsent(name, hits) != null)
      throw new AssertionError(name);
    CallLog.active.set(hits);
  }

  @Override
  public void executionFinished(
      TestIdentifier test, org.junit.platform.engine.TestExecutionResult result) {
    if (test.isTest()) CallLog.active.remove();
  }

  static byte[] instrument(byte[] bytes) {
    var reader = new ClassReader(bytes);
    var writer = new ClassWriter(reader, ClassWriter.COMPUTE_MAXS);
    reader.accept(
        new ClassVisitor(ASM9, writer) {
          @Override
          public MethodVisitor visitMethod(
              int access, String name, String desc, String sig, String[] exceptions) {
            var base = super.visitMethod(access, name, desc, sig, exceptions);
            return new MethodVisitor(ASM9, base) {
              String key(String owner, String member, String type) {
                String raw = owner.replace('/', '.') + "#" + member + type;
                if (!owners.contains(owner)) return null;
                return labels.getOrDefault(raw, raw);
              }

              void emit(String symbol, String phase) {
                super.visitLdcInsn(symbol);
                super.visitLdcInsn(phase);
                super.visitMethodInsn(
                    INVOKESTATIC,
                    "CallLog",
                    "mark",
                    "(Ljava/lang/String;Ljava/lang/String;)V",
                    false);
              }

              @Override
              public void visitMethodInsn(
                  int op, String owner, String member, String type, boolean face) {
                String symbol = key(owner, member, type);
                if (symbol != null) {
                  candidates.add(symbol);
                  emit(symbol, "before");
                }
                super.visitMethodInsn(op, owner, member, type, face);
                if (symbol != null) emit(symbol, "after");
              }

              @Override
              public void visitInvokeDynamicInsn(
                  String name, String desc, Handle bootstrap, Object... args) {
                super.visitInvokeDynamicInsn(name, desc, bootstrap, args);
                if (bootstrap.getOwner().equals("java/lang/invoke/LambdaMetafactory")
                    && args.length > 1
                    && args[1] instanceof Handle target) {
                  String symbol = key(target.getOwner(), target.getName(), target.getDesc());
                  if (symbol != null) {
                    references.add(symbol);
                    emit(symbol, "reference");
                  }
                }
              }
            };
          }
        },
        0);
    return writer.toByteArray();
  }

  public static void main(String[] args) throws Exception {
    Path source = Path.of(args[0]), out = Path.of(args[1]);
    for (String cls : Files.readAllLines(out.resolve("owners"))) owners.add(cls.replace('.', '/'));
    for (String row : Files.readAllLines(out.resolve("aliases"))) {
      String[] fields = row.split("\t");
      labels.put(fields[0], fields[1]);
    }
    // Child JVMs may use the test directory alone. They have no active window.
    try (var bytes = CallLog.class.getResourceAsStream("/CallLog.class")) {
      Files.copy(Objects.requireNonNull(bytes), out.resolve("CallLog.class"));
    }
    try (var walk = Files.walk(source)) {
      for (Path p : walk.filter(q -> q.toString().endsWith(".class")).toList()) {
        Path copy = out.resolve(source.relativize(p));
        Files.createDirectories(copy.getParent());
        Files.write(copy, instrument(Files.readAllBytes(p)));
      }
    }
    var tests = Files.readAllLines(out.resolve("roots"));
    var request =
        LauncherDiscoveryRequestBuilder.request()
            .configurationParameter("junit.jupiter.execution.parallel.enabled", "false");
    for (String test : tests)
      request.selectors(
          org.junit.platform.engine.discovery.DiscoverySelectors.selectMethod(
              test.replace('.', '#')));
    var listener = new SummaryGeneratingListener();
    LauncherFactory.create().execute(request.build(), new CallWindows(), listener);
    var result = listener.getSummary();
    if (!records.keySet().equals(new TreeSet<>(tests))
        || result.getTestsSucceededCount() != tests.size()
        || result.getTotalFailureCount() != 0
        || result.getTestsSkippedCount() != 0
        || result.getTestsAbortedCount() != 0) {
      result.printFailuresTo(new java.io.PrintWriter(System.err, true));
      throw new AssertionError("test selection");
    }
    Files.writeString(
        out.resolve("hits.json"),
        new Gson()
            .toJson(
                new TreeMap<>(
                    Map.of(
                        "records", records, "candidates", candidates, "references", references))));
  }
}
