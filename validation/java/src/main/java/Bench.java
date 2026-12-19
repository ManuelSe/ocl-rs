import java.util.*;

public class Bench {
  public static void main(String[] args) {
    var times = new ArrayList<Long>();
    var expected = Runner.parse(args[0]).getIDCode();
    for (int i = -Integer.parseInt(args[1]); i < Integer.parseInt(args[2]); i++) {
      long start = System.nanoTime();
      for (int j = 0; j < Integer.parseInt(args[3]); j++)
        if (!expected.equals(Runner.parse(args[0]).getIDCode())) throw new AssertionError();
      if (i >= 0) times.add(System.nanoTime() - start);
    }
    System.out.println(Runner.JSON.toJson(Map.of("ns", times, "idcode", expected)));
  }
}
