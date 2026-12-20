import com.sun.source.tree.*;
import com.sun.source.util.*;
import java.nio.file.*;
import java.util.*;
import java.util.jar.*;
import javax.lang.model.element.*;
import javax.lang.model.type.*;
import javax.lang.model.util.*;
import javax.tools.*;
import org.objectweb.asm.*;

public class Inventory {
  static Trees trees;
  static Elements elements;
  static Types types;
  static Map<String, Integer> binary = new TreeMap<>();
  static Map<String, Object> declarations = new TreeMap<>();
  static Map<String, Object> sources = new TreeMap<>();

  // javac emits captured fields in constructor argument order within each group.
  // Only accept the resulting descriptor if it exists in the same class file.
  static final Map<String, Map<String, String>> captures = new TreeMap<>();

  static void register(String key, int access) {
    if (binary.putIfAbsent(key, access) != null)
      throw new IllegalStateException("duplicate binary ID " + key);
  }

  static void compiled(Path jar) throws Exception {
    try (var file = new JarFile(jar.toFile())) {
      for (var entry : Collections.list(file.entries())) {
        if (!entry.getName().endsWith(".class")) continue;
        var reader = new ClassReader(file.getInputStream(entry));
        String owner = reader.getClassName().replace('/', '.');
        register(owner, reader.getAccess());
        reader.accept(
            new ClassVisitor(Opcodes.ASM9) {
              public MethodVisitor visitMethod(int a, String n, String d, String s, String[] e) {
                register(owner + "#" + n + d, a);
                return null;
              }

              public FieldVisitor visitField(int a, String n, String d, String s, Object v) {
                if ((a & (Opcodes.ACC_FINAL | Opcodes.ACC_SYNTHETIC | Opcodes.ACC_STATIC))
                        == (Opcodes.ACC_FINAL | Opcodes.ACC_SYNTHETIC)
                    && (n.matches("this[$][0-9]+") || n.startsWith("val$")))
                  captures.computeIfAbsent(owner, k -> new LinkedHashMap<>()).put(n, d);
                register(owner + "#" + n + ":" + d, a);
                return null;
              }
            },
            ClassReader.SKIP_CODE);
      }
    }
  }

  static String name(TypeElement t) {
    return elements.getBinaryName(t).toString();
  }

  static String descriptor(TypeMirror t) {
    return switch (t.getKind()) {
      case BOOLEAN -> "Z";
      case BYTE -> "B";
      case SHORT -> "S";
      case CHAR -> "C";
      case INT -> "I";
      case FLOAT -> "F";
      case LONG -> "J";
      case DOUBLE -> "D";
      case VOID -> "V";
      case ARRAY -> "[" + descriptor(((ArrayType) t).getComponentType());
      case DECLARED -> "L" + name((TypeElement) types.asElement(t)).replace('.', '/') + ";";
      case TYPEVAR, INTERSECTION -> descriptor(types.erasure(t));
      default ->
          throw new IllegalArgumentException("Unsupported JVM signature " + t.getKind() + " " + t);
    };
  }

  static String id(Element e) {
    if (e instanceof TypeElement t) return name(t);
    TypeElement owner = (TypeElement) e.getEnclosingElement();
    String key = name(owner) + "#" + e.getSimpleName();
    if (e instanceof ExecutableElement m) {
      StringBuilder args = new StringBuilder("(");
      if (e.getKind() == ElementKind.CONSTRUCTOR) {
        if (owner.getKind() == ElementKind.ENUM) args.append("Ljava/lang/String;I");
        if (owner.getNestingKind() == NestingKind.MEMBER
            && !owner.getModifiers().contains(Modifier.STATIC))
          args.append(descriptor(owner.getEnclosingElement().asType()));
      }
      for (var p : m.getParameters()) args.append(descriptor(p.asType()));
      return key + args + ")" + descriptor(m.getReturnType());
    }
    return key + ":" + descriptor(e.asType());
  }

  static boolean member(Element e) {
    return e instanceof TypeElement
        || e instanceof VariableElement
        || e.getKind() == ElementKind.CONSTRUCTOR
        || e.getKind() == ElementKind.METHOD;
  }

  static void record(Element e, String src) {
    String key = id(e);
    Map<String, Object> row = new TreeMap<>();
    row.put("kind", e.getKind().toString());
    row.put("source", src);
    row.put("modifiers", e.getModifiers().toString());
    row.put("signature", e.asType().toString());
    if (elements.isDeprecated(e)) row.put("deprecated", true);
    var path = trees.getPath(e);
    if (path != null) {
      var unit = path.getCompilationUnit();
      long pos = trees.getSourcePositions().getStartPosition(unit, path.getLeaf());
      row.put("line", unit.getLineMap().getLineNumber(pos));
    }
    if (elements.getOrigin(e) != Elements.Origin.EXPLICIT || path == null)
      row.put("implicit", true);
    if (e instanceof VariableElement v && v.getConstantValue() != null)
      row.put("constant", v.getConstantValue().toString());
    if (e instanceof ExecutableElement m) {
      if (!m.getThrownTypes().isEmpty()) row.put("throws", m.getThrownTypes().toString());
      if (m.isVarArgs()) row.put("varargs", true);
    }
    if (e instanceof TypeElement t) {
      row.put("package", elements.getPackageOf(t).toString());
      row.put("extends", t.getSuperclass().toString());
      row.put("interfaces", t.getInterfaces().toString());
      var inherited = new TreeSet<String>();
      for (var m : elements.getAllMembers(t))
        if (member(m) && !m.getEnclosingElement().equals(t)) inherited.add(id(m));
      row.put("inherited", inherited);
    }
    if (e.getKind() == ElementKind.CONSTRUCTOR
        && e.getEnclosingElement() instanceof TypeElement owner
        && (owner.getNestingKind() == NestingKind.ANONYMOUS
            || owner.getNestingKind() == NestingKind.LOCAL)
        && Boolean.TRUE.equals(row.get("implicit"))
        && !e.getModifiers().contains(Modifier.PUBLIC)
        && !binary.containsKey(key)) {
      var fields = captures.getOrDefault(name(owner), Map.of());
      var outer = new StringBuilder();
      var locals = new StringBuilder();
      fields.forEach((field, type) -> (field.startsWith("this$") ? outer : locals).append(type));
      String descriptor = key.substring(key.indexOf('(') + 1, key.indexOf(')'));
      String expanded = name(owner) + "#<init>(" + outer + descriptor + locals + ")V";
      if (!fields.isEmpty() && Integer.valueOf(0).equals(binary.get(expanded))) {
        row.put("binaryConstructor", expanded);
        row.put("captures", new ArrayList<>(fields.keySet()));
      }
    }
    var access = binary.remove(row.getOrDefault("binaryConstructor", key));
    if (e.getModifiers().contains(Modifier.PUBLIC) && (access == null || (access & 1) == 0))
      throw new IllegalStateException("unmatched public signature " + key);
    if (access == null) row.put("unmatched", true);
    if (declarations.put(key, row) != null) throw new IllegalStateException(key);
  }

  static void scan(CompilationUnitTree unit, Path root) {
    String src = root.relativize(Path.of(unit.getSourceFile().toUri())).toString();
    var dependencies = new TreeSet<String>();
    var calls = new TreeMap<String, String>();
    new TreePathScanner<Void, Void>() {
      void dependency() {
        var e = trees.getElement(getCurrentPath());
        while (e != null && !(e instanceof TypeElement)) e = e.getEnclosingElement();
        if (e instanceof TypeElement t) dependencies.add(name(t));
      }

      public Void visitIdentifier(IdentifierTree node, Void p) {
        dependency();
        return super.visitIdentifier(node, p);
      }

      public Void visitMemberSelect(MemberSelectTree node, Void p) {
        dependency();
        return super.visitMemberSelect(node, p);
      }

      public Void visitMethodInvocation(MethodInvocationTree node, Void p) {
        var method = trees.getElement(getCurrentPath());
        String call = method.getSimpleName().toString();
        if (call.matches(
            "getResource(AsStream)?|forName|loadClass|loadLibrary|newInstance|load"
                + "|get(Declared)?(Method|Field|Constructor)s?|invoke|setAccessible")) {
          String expression = node.toString().replaceAll("\\s+", " ");
          String target = id(method);
          String previous = calls.putIfAbsent(expression, target);
          if (previous != null && !target.equals(previous))
            throw new IllegalStateException("ambiguous call " + expression);
        }
        return super.visitMethodInvocation(node, p);
      }

      public Void visitClass(ClassTree node, Void p) {
        var t = (TypeElement) trees.getElement(getCurrentPath());
        record(t, src);
        for (var e : t.getEnclosedElements())
          if (member(e) && !(e instanceof TypeElement)) record(e, src);
        return super.visitClass(node, p);
      }
    }.scan(unit, null);
    var row = new TreeMap<String, Object>();
    row.put("references", dependencies);
    row.put("dynamic", calls.keySet());
    if (!calls.isEmpty()) row.put("dynamicTargets", calls);
    sources.put(src, row);
  }

  public static void main(String[] args) throws Exception {
    Path root = Path.of(args[0]).toAbsolutePath();
    compiled(Path.of(args[1]));
    var compiler = ToolProvider.getSystemJavaCompiler();
    var diagnostics = new DiagnosticCollector<JavaFileObject>();
    try (var files = compiler.getStandardFileManager(diagnostics, Locale.ROOT, null);
        var walk = Files.walk(root.resolve("src/main/java"))) {
      var units =
          files.getJavaFileObjectsFromPaths(
              walk.filter(f -> f.toString().endsWith(".java")).sorted().toList());
      var task =
          (JavacTask)
              compiler.getTask(
                  null,
                  files,
                  diagnostics,
                  List.of("-proc:none", "-source", "8", "-target", "8", "-classpath", args[2]),
                  null,
                  units);
      var parsed = task.parse();
      task.analyze();
      for (var d : diagnostics.getDiagnostics())
        if (d.getKind() == Diagnostic.Kind.ERROR) throw new IllegalStateException(d.toString());
      trees = Trees.instance(task);
      elements = task.getElements();
      types = task.getTypes();
      for (var u : parsed) scan(u, root);
    }
    System.out.println(
        Runner.JSON.toJson(
            Map.of("sources", sources, "api", declarations, "compiledOnly", binary)));
  }
}
