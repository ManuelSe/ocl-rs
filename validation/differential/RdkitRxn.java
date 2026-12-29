import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;

/** Emit the actual OCL output for an independent reader, without the CcdRxn helper pass. */
public final class RdkitRxn {
  public static void main(String[] args) throws IOException {
    var json = new GsonBuilder().setStrictness(Strictness.STRICT).create();
    var out = System.out;
    System.setOut(System.err);
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    String line;
    while ((line = in.readLine()) != null) {
      var row = json.fromJson(line, JsonObject.class);
      var result = new JsonObject();
      result.add("id", row.get("id"));
      for (int v = 2; v <= 3; v++) {
        String key = "rxn" + v;
        try {
          var r = new Reaction();
          if (!new RXNFileParser().parse(r, row.get("rxn").getAsString(), true))
            throw new IllegalArgumentException("RXN rejected");
          result.addProperty(
              key,
              v == 2 ? new RXNFileCreator(r).getRXNfile() : new RXNFileV3Creator(r).getRXNfile());
        } catch (Exception | AssertionError e) {
          result.addProperty(key + "Error", e.getClass().getSimpleName());
          e.printStackTrace(System.err);
        }
      }
      out.println(json.toJson(result));
    }
  }
}
