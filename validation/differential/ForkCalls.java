import java.io.PrintStream;
import java.util.*;

/** Use the same compiler model as the test inventory, starting at child entry points. */
class ForkCalls {
  public static void main(String[] args) throws Exception {
    var out = System.out;
    try (var sink = new PrintStream(java.io.OutputStream.nullOutputStream())) {
      System.setOut(sink);
      Evidence.main(args);
    } finally {
      System.setOut(out);
    }
    var result = new TreeMap<String, Set<String>>();
    for (String method : Evidence.calls.keySet()) {
      if (!method.endsWith("#main([Ljava/lang/String;)V")) continue;
      String owner = method.substring(0, method.indexOf('#'));
      if (!owner.contains("Test")) continue;
      var calls = new TreeSet<String>();
      Evidence.follow(method, calls);
      calls.removeIf(id -> !Inventory.binary.containsKey(id.substring(0, id.indexOf('#'))));
      result.put(owner, calls);
    }
    out.println(Runner.JSON.toJson(result));
  }
}
