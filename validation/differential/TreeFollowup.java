import java.io.*;

public class TreeFollowup {
  public static void main(String[] args) throws Exception {
    PrintStream out = System.out;
    System.setOut(System.err);
    BufferedReader input = new BufferedReader(new InputStreamReader(System.in));
    String row;
    while ((row = input.readLine()) != null) {
      String key = row.substring(0, row.indexOf(' '));
      for (int mode : new int[] {0, 2, 4, 6})
        out.println(key + " " + mode + " " + TreeOrders.evaluate(row, mode));
    }
  }
}
