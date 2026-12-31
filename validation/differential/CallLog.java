import java.util.*;

public final class CallLog {
  static final ThreadLocal<Map<String, Set<String>>> active = new ThreadLocal<>();

  public static void mark(String key, String phase) {
    var seen = active.get();
    if (seen != null) seen.computeIfAbsent(phase, x -> new TreeSet<>()).add(key);
  }
}
