import com.sun.source.tree.*;
import com.sun.source.util.*;
import java.nio.file.*;
import java.util.*;
import javax.lang.model.element.*;
import javax.tools.*;

/** Resolve direct and helper-mediated invocations to their declaring JVM signatures. */
public class Evidence {
  static final Map<String, Set<String>> calls = new TreeMap<>();
  static final Map<String, String> roots = new TreeMap<>();

  static void index(CompilationUnitTree unit) {
    new TreePathScanner<Void, String>() {
      public Void visitMethod(MethodTree node, String caller) {
        var e = Inventory.trees.getElement(getCurrentPath());
        String id = Inventory.id(e);
        calls.put(id, new TreeSet<>());
        if (e.getAnnotationMirrors().stream()
            .anyMatch(a -> a.getAnnotationType().toString().equals("org.junit.jupiter.api.Test")))
          roots.put(e.getEnclosingElement() + "." + e.getSimpleName(), id);
        if (id.startsWith("StateTrace#main(") || id.startsWith("Runner#main("))
          roots.put(e.getEnclosingElement() + ".main", id);
        return super.visitMethod(node, id);
      }

      void add(String caller) {
        var e = Inventory.trees.getElement(getCurrentPath());
        if (caller != null && e instanceof ExecutableElement) {
          // Follow source helpers in any package. Binary calls still require a public OCL member.
          if (Inventory.trees.getTree(e) != null
              || (e.getModifiers().contains(Modifier.PUBLIC)
                  && e.getEnclosingElement() instanceof TypeElement owner
                  && Inventory.binary.containsKey(Inventory.name(owner)))) {
            calls.get(caller).add(Inventory.id(e));
          }
        }
      }

      public Void visitMethodInvocation(MethodInvocationTree node, String caller) {
        add(caller);
        return super.visitMethodInvocation(node, caller);
      }

      public Void visitMemberReference(MemberReferenceTree node, String caller) {
        if (!(node.getQualifierExpression() instanceof ArrayTypeTree)) add(caller);
        return super.visitMemberReference(node, caller);
      }

      public Void visitNewClass(NewClassTree node, String caller) {
        add(caller);
        return super.visitNewClass(node, caller);
      }
    }.scan(unit, null);
  }

  static void follow(String id, Set<String> seen) {
    if (seen.add(id)) for (String callee : calls.getOrDefault(id, Set.of())) follow(callee, seen);
  }

  public static void main(String[] args) throws Exception {
    Inventory.compiled(Path.of(args[1]));
    var compiler = ToolProvider.getSystemJavaCompiler();
    var diagnostics = new DiagnosticCollector<JavaFileObject>();
    try (var files = compiler.getStandardFileManager(diagnostics, Locale.ROOT, null);
        var walk = Files.walk(Path.of(args[0]))) {
      var units =
          files.getJavaFileObjectsFromPaths(
              walk.filter(f -> f.toString().endsWith(".java")).sorted().toList());
      var task =
          (JavacTask)
              compiler.getTask(
                  null,
                  files,
                  diagnostics,
                  List.of("-proc:none", "-classpath", System.getProperty("java.class.path")),
                  null,
                  units);
      var parsed = task.parse();
      task.analyze();
      for (var d : diagnostics.getDiagnostics())
        if (d.getKind() == Diagnostic.Kind.ERROR) throw new IllegalStateException(d.toString());
      Inventory.trees = Trees.instance(task);
      Inventory.elements = task.getElements();
      Inventory.types = task.getTypes();
      for (var u : parsed) index(u);
    }
    var result = new TreeMap<String, Set<String>>();
    roots.forEach(
        (name, id) -> {
          var ids = new TreeSet<String>();
          follow(id, ids);
          // Follow helpers of all visibilities. Keep public upstream calls and let the source
          // inventory reject a mismatch in the resolved descriptor.
          ids.removeIf(i -> !Inventory.binary.containsKey(i.substring(0, i.indexOf('#'))));
          result.put(name, ids);
        });
    System.out.println(Runner.JSON.toJson(result));
  }
}
