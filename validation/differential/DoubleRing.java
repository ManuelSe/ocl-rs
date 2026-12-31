import java.util.*;

class DoubleRing extends PendingRing {
  public static void main(String[] args) {
    for (n = 3; n <= 8; n++) {
      full = (1 << n) - 1;
      for (type = 1; type <= 2; type++) {
        Map<String, Set<Integer>> byKey = new HashMap<>();
        Map<Set<Integer>, String> bySet = new HashMap<>();
        for (int a = 1; a < full; a++)
          for (int b = a + 1; b < full; b++) {
            if ((a & b) != 0 || (n > 6 && (rev(a) != a || rev(b) != b))) continue;
            String[] ids = new String[full + 1];
            for (int w = 0; w <= full; w++) ids[w] = id(w, a, b, 0, 0);
            for (int w = 0; w <= full; w++) {
              Set<Integer> e = alternatives(w, List.of(a, b));
              String k = ids[w];
              int err = 0;
              if (!k.equals(ids[w ^ a])) err |= 1;
              if (!k.equals(ids[w ^ b])) err |= 2;
              if (!k.equals(id(w, a, b, 0, 91))) err |= 4;
              if (!k.equals(id(full ^ rev(w), rev(a), rev(b), 0, 0))) err |= 8;
              if (!k.equals(id(w, b, a, 0, 0))) err |= 16;
              if (!e.equals(read(k))) err |= 32;
              if (!e.equals(byKey.computeIfAbsent(k, t -> e))) err |= 64;
              if (!k.equals(bySet.computeIfAbsent(e, t -> k))) err |= 128;
              System.out.println(
                  n + " " + type + " " + a + " " + b + " " + w + " " + err + " " + k);
            }
          }
      }
    }
  }
}
