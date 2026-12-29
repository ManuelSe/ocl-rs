import com.actelion.research.chem.forcefield.mmff.PeriodicTable;
import com.actelion.research.chem.forcefield.mmff.SortedPair;
import com.actelion.research.chem.prediction.ParameterizedStringList;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Hashtable;
import java.util.HexFormat;

/** Characterize exact results. The driver supplies the operations and separate expectations. */
public class LeafBehavior {
  private final ParameterizedStringList[] lists = {
    new ParameterizedStringList(), new ParameterizedStringList()
  };
  private final Hashtable<SortedPair, Integer> table = new Hashtable<>();
  private final HashMap<SortedPair, Integer> map = new HashMap<>();

  private static final class Derived extends SortedPair {
    Derived(int a, int b) {
      super(a, b);
    }
  }

  // Encode code units, never Unicode scalar values or strings with replacement characters.
  private static String encode(String value) {
    if (value == null) return "-";
    var result = new StringBuilder("+");
    for (char c : value.toCharArray()) result.append(HexFormat.of().toHexDigits(c));
    return result.toString();
  }

  private static String decode(String hex) {
    if (hex.equals("-")) return null;
    if (!hex.startsWith("+") || hex.length() % 4 != 1) throw new IllegalArgumentException(hex);
    var text = new StringBuilder();
    for (int i = 1; i < hex.length(); i += 4) text.append((char)Integer.parseInt(hex, i, i+4, 16));
    return text.toString();
  }

  @SuppressWarnings({"rawtypes", "unchecked"})
  private String observe(String[] parts) throws ReflectiveOperationException {
    String op = parts[0];
    int a = Integer.parseInt(parts[1]);
    if (op.equals("row")) return PeriodicTable.row(a) + " " + PeriodicTable.rowtm(a);
    if (op.equals("tag")) {
      // Reading fields through reflection avoids javac inlining a value from another build.
      return String.valueOf(ParameterizedStringList.class.getField(parts[2]).getInt(null));
    }
    if (op.equals("size")) return String.valueOf(lists[a].getSize());
    int b = Integer.parseInt(parts[2]);
    switch (op) {
      case "add":
        lists[a].add(decode(parts[3]), b);
        return String.valueOf(lists[a].getSize());
      case "text":
        return encode(lists[a].getStringAt(b));
      case "type":
        return String.valueOf(lists[a].getStringTypeAt(b));
    }
    var pair = new SortedPair(a, b);
    Comparable erased = pair;
    switch (op) {
      case "pair":
        var derived = new Derived(b, a);
        return pair.a + " " + pair.b + " " + pair + " " + pair.hashCode()
            + " " + pair.equals(derived) + " " + derived.equals(pair);
      case "compare":
        var second = new SortedPair(Integer.parseInt(parts[3]), Integer.parseInt(parts[4]));
        return pair.equals(second) + " " + Integer.signum(pair.compareTo(second))
            + " " + Integer.signum(erased.compareTo(second));
      case "null":
        return String.valueOf(pair.compareTo(null));
      case "erasedNull":
        return String.valueOf(erased.compareTo(null));
      case "wrong":
        return String.valueOf(erased.compareTo("other"));
      case "put":
        int value = Integer.parseInt(parts[3]);
        return table.put(pair, value) + " " + table.size()
            + " " + map.put(pair, value) + " " + map.size();
      case "get":
        return table.get(pair) + " " + map.get(pair);
      default:
        throw new IllegalArgumentException(op);
    }
  }

  public static void main(String[] args) throws Exception {
    var probe = new LeafBehavior();
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out = new PrintWriter(System.out, false, StandardCharsets.US_ASCII);
    for (String line; (line = in.readLine()) != null; ) {
      String observation;
      try {
        observation = probe.observe(line.split(" "));
      } catch (IndexOutOfBoundsException | NullPointerException | ClassCastException expected) {
        observation = expected.getClass().getSimpleName();
      }
      out.println(line + "\t" + observation);
    }
    if (out.checkError()) throw new IllegalStateException("incomplete capture");
  }
}
