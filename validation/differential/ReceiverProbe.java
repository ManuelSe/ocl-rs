import static org.objectweb.asm.Opcodes.*;

import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;
import org.junit.platform.engine.support.descriptor.MethodSource;
import org.junit.platform.launcher.*;
import org.junit.platform.launcher.core.*;
import org.junit.platform.launcher.listeners.SummaryGeneratingListener;
import org.objectweb.asm.*;

/** Record receiver types in temporary test copies. No transformation of the reference JAR. */
public class ReceiverProbe implements TestExecutionListener {
  // Worker events are accepted only in a JVM running one selected test.
  private static volatile String isolated;
  private static boolean single;
  private static final ThreadLocal<String> root = new ThreadLocal<>();
  private static final Map<String, Set<String>> attempts = new TreeMap<>();
  private static final Map<String, Set<String>> returns = new TreeMap<>();
  private static final Set<String> tests = new TreeSet<>();

  @Override
  public void executionStarted(TestIdentifier test) {
    if (test.isTest()) {
      var method = (MethodSource) test.getSource().orElseThrow();
      String name = method.getClassName() + "." + method.getMethodName();
      if (root.get() != null || !tests.add(name)) throw new AssertionError(name);
      root.set(name);
      if (single) isolated = name;
    }
  }

  @Override
  public void executionFinished(TestIdentifier test, org.junit.platform.engine.TestExecutionResult result) {
    if (test.isTest()) {
      isolated = null;
      root.remove();
    }
  }

  private static String type(Object receiver) {
    if (receiver == null) return "<null>";
    Class<?> c = receiver.getClass();
    if (c.isHidden()) return "<hidden>";
    if (java.lang.reflect.Proxy.isProxyClass(c)) return "<proxy>";
    return c.getName();
  }

  public static synchronized String before(Object receiver, String target) {
    String test = single ? isolated : root.get();
    if (test == null) return null;
    String key = target + "\t" + type(receiver);
    attempts.computeIfAbsent(test, t -> new TreeSet<>()).add(key);
    return key;
  }

  public static synchronized void after(String key) {
    String test = single ? isolated : root.get();
    if (test != null && key != null) returns.computeIfAbsent(test, t -> new TreeSet<>()).add(key);
  }

  static byte[] transform(byte[] bytes, Set<String> targets) {
    var reader = new ClassReader(bytes);
    var locals = new HashMap<String, Integer>();
    reader.accept(new ClassVisitor(ASM9) {
      public MethodVisitor visitMethod(int access, String name, String desc, String sig, String[] ex) {
        return new MethodVisitor(ASM9) {
          public void visitMaxs(int stack, int count) { locals.put(name + desc, count); }
        };
      }
    }, ClassReader.SKIP_DEBUG | ClassReader.SKIP_FRAMES);

    var writer = new ClassWriter(reader, ClassWriter.COMPUTE_MAXS);
    reader.accept(new ClassVisitor(ASM9, writer) {
      public MethodVisitor visitMethod(int access, String name, String desc, String sig, String[] ex) {
        var method = super.visitMethod(access, name, desc, sig, ex);
        return new MethodVisitor(ASM9, method) {
          @Override
          public void visitMethodInsn(int opcode, String owner, String member, String descriptor, boolean face) {
            String target = owner.replace('/', '.') + "#" + member + descriptor;
            if ((opcode != INVOKEINTERFACE && opcode != INVOKEVIRTUAL) || !targets.contains(target)) {
              super.visitMethodInsn(opcode, owner, member, descriptor, face);
              return;
            }
            // Spill arguments above the existing locals, keeping the original receiver on
            // the stack. Two slots per argument accommodate long and double. No new jumps.
            int start = locals.get(name + desc);
            Type[] args = Type.getArgumentTypes(descriptor);
            int key = start + 2 * args.length;
            for (int i = args.length - 1; i >= 0; i--)
              mv.visitVarInsn(args[i].getOpcode(ISTORE), start + 2 * i);
            mv.visitInsn(DUP);
            mv.visitLdcInsn(target);
            mv.visitMethodInsn(INVOKESTATIC, "ReceiverProbe", "before",
                "(Ljava/lang/Object;Ljava/lang/String;)Ljava/lang/String;", false);
            mv.visitVarInsn(ASTORE, key);
            for (int i = 0; i < args.length; i++)
              mv.visitVarInsn(args[i].getOpcode(ILOAD), start + 2 * i);
            super.visitMethodInsn(opcode, owner, member, descriptor, face);
            mv.visitVarInsn(ALOAD, key);
            mv.visitMethodInsn(INVOKESTATIC, "ReceiverProbe", "after", "(Ljava/lang/String;)V", false);
          }
        };
      }
    }, 0);
    return writer.toByteArray();
  }

  public static void main(String[] args) throws Exception {
    Path out = Path.of(args[0]);
    Path source = Path.of(args[1]);
    var targets = new TreeSet<>(Files.readAllLines(out.resolve("targets")));
    try (var paths = Files.walk(source)) {
      for (Path file : paths.filter(p -> p.toString().endsWith(".class")).toList()) {
        var dest = out.resolve(source.relativize(file));
        Files.createDirectories(dest.getParent());
        Files.write(dest, transform(Files.readAllBytes(file), targets));
      }
    }
    var request = LauncherDiscoveryRequestBuilder.request()
        .configurationParameter("junit.jupiter.execution.parallel.enabled", "false");
    var names = new TreeSet<>(Files.readAllLines(out.resolve("roots")));
    single = names.size() == 1;
    for (String name : names)
      request.selectors(org.junit.platform.engine.discovery.DiscoverySelectors.selectMethod(
          name.replace('.', '#')));
    var counts = new SummaryGeneratingListener();
    LauncherFactory.create().execute(request.build(), new ReceiverProbe(), counts);
    var result = counts.getSummary();
    if (!tests.equals(names) || result.getTestsSucceededCount() != names.size()
        || result.getTotalFailureCount() != 0 || result.getTestsSkippedCount() != 0
        || result.getTestsAbortedCount() != 0) {
      result.printFailuresTo(new java.io.PrintWriter(System.err, true));
      throw new AssertionError("Incomplete receiver probe");
    }
    Files.writeString(out.resolve("observed.json"),
        new Gson().toJson(new TreeMap<>(Map.of("tests", tests, "attempts", attempts, "returns", returns))));
  }
}
