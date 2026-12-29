import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;

/** One development projection row in one atom order, in its own JVM. */
class SingleRingOrder {
  public static void main(String[] args) throws Exception {
    var gson = new Gson();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    var row = gson.fromJson(input.readLine(), CcdShortcuts.Input.class);
    if (input.readLine() != null || !row.id().equals(args[0]))
      throw new AssertionError("input ID");
    System.out.println(gson.toJson(CcdShortcuts.run(row, Boolean.parseBoolean(args[1]))));
  }
}
