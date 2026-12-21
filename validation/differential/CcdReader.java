import com.actelion.research.chem.MolfileParser;
import com.actelion.research.chem.StereoMolecule;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/**
 * UTF-8 JSON lines, one complete Molfile per {id,mol}. Input order includes explicit H. Coordinates
 * are OCL's (x,-y,-z), parsed via float in both variants, with no unit or scale conversion. CCD
 * coordinates in angstroms therefore remain in angstroms. Mass 0 denotes natural abundance. Bonds
 * are in OCL iteration order with zero-based input endpoints. Compare as undirected edges.
 * getBondOrder() reports 1 for explicit delocalization and 0 for dative bonds.
 */
public final class CcdReader {
  private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();

  private record Result(String id, boolean ok, Number[][] atoms, int[][] bonds, String error) {}

  private static Result failure(String id, String category) {
    return new Result(id, false, null, null, category);
  }

  private static Result observe(String id, String mol) {
    var parser = new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP);
    var m = new StereoMolecule();
    if (!parser.parse(m, mol)) return failure(id, "molfile");

    // V2000 prepares parities internally and can move plain H to the end. The saved map
    // goes from input to OCL indices. V3000 leaves encounter order intact. Requesting
    // a hydrogen map there would predict a reorder that has not actually happened.
    int[] map = parser.isV3000() ? null : parser.getHandleHydrogenMap();
    int n = m.getAllAtoms();
    if (map != null && map.length != n) return failure(id, "atom-map");
    int[] input = new int[n];
    Arrays.fill(input, -1);
    Number[][] atoms = new Number[n][];
    for (int i = 0; i < n; i++) {
      int a = map == null ? i : map[i];
      if (a < 0 || a >= n || input[a] != -1) return failure(id, "atom-map");
      input[a] = i;
      double x = m.getAtomX(a), y = m.getAtomY(a), z = m.getAtomZ(a);
      if (!Double.isFinite(x) || !Double.isFinite(y) || !Double.isFinite(z))
        return failure(id, "nonfinite");
      atoms[i] = new Number[] {m.getAtomicNo(a), m.getAtomMass(a), m.getAtomCharge(a), x, y, z};
    }
    int[][] bonds = new int[m.getAllBonds()][];
    for (int b = 0; b < bonds.length; b++) {
      bonds[b] =
          new int[] {input[m.getBondAtom(0, b)], input[m.getBondAtom(1, b)], m.getBondOrder(b)};
    }
    return new Result(id, true, atoms, bonds, null);
  }

  private static boolean string(JsonElement value) {
    return value != null && value.isJsonPrimitive() && value.getAsJsonPrimitive().isString();
  }

  private static Result read(String line) {
    JsonObject request;
    try {
      request = JSON.fromJson(line, JsonObject.class);
    } catch (JsonParseException ex) {
      return failure("", "input");
    }
    if (request == null || !string(request.get("id"))) return failure("", "input");
    String id = request.get("id").getAsString();
    if (!string(request.get("mol"))) return failure(id, "input");
    try {
      return observe(id, request.get("mol").getAsString());
    } catch (RuntimeException ex) {
      return failure(id, "parser-exception");
    } catch (StackOverflowError ex) {
      return failure(id, "stack-overflow");
    }
  }

  private static void stream(BufferedReader in, Writer out) throws IOException {
    String line;
    while ((line = in.readLine()) != null) {
      out.write(JSON.toJson(read(line)));
      out.write('\n');
      out.flush();
    }
  }

  private static void expect(List<String> lines, int index, String expected) {
    var actual = JsonParser.parseString(lines.get(index));
    if (!JsonParser.parseString(expected).equals(actual))
      throw new AssertionError("Unexpected CCD reader result at row " + index + " " + actual);
  }

  private static void selfTest() throws IOException {
    // H-13C(=O)-O- with an initial H to exercise reindexing in both tables.
    String formate =
        """
        formate
          synthetic

          4  3  0  0  0  0            999 V2000
            0.1234    2.5000   -3.2500 H   0  0
            1.0000    2.5000   -3.2500 C   0  0
            1.5000    3.5000   -3.2500 O   0  0
            1.5000    1.5000   -3.2500 O   0  0
          1  2  1  0
          2  3  2  0
          2  4  1  0
        M  CHG  1   4  -1
        M  ISO  1   2  13
        M  END
        """;
    String hcn =
        """
        HCN
          synthetic

          0  0  0     0  0            999 V3000
        M  V30 BEGIN CTAB
        M  V30 COUNTS 3 2 0 0 0
        M  V30 BEGIN ATOM
        M  V30 1 H 1 2 3 0
        M  V30 2 C 2 2 3 0 MASS=13
        M  V30 3 N 3 2 3 0
        M  V30 END ATOM
        M  V30 BEGIN BOND
        M  V30 1 1 1 2
        M  V30 2 3 2 3
        M  V30 END BOND
        M  V30 END CTAB
        M  END
        """;
    var rows =
        List.of(
            JSON.toJson(Map.of("id", "α", "mol", formate)),
            "{",
            "{\"id\":\"empty\",\"mol\":\"\"}",
            "{\"id\":\"missing\"}",
            JSON.toJson(Map.of("id", "nonfinite", "mol", hcn.replace("H 1 2 3", "H NaN 2 3"))),
            JSON.toJson(Map.of("id", "α", "mol", hcn)));
    var out = new StringWriter();
    stream(new BufferedReader(new StringReader(String.join("\n", rows))), out);
    var results = out.toString().lines().toList();
    if (results.size() != rows.size()) throw new AssertionError("Unexpected CCD reader row count");
    // 0.1234 rounds to 0.1234000027179718 in binary32. The H bond moves to the last slot.
    expect(
        results,
        0,
        """
        {"id":"α","ok":true,
         "atoms":[[1,0,0,0.1234000027179718,-2.5,3.25],[6,13,0,1,-2.5,3.25],
                  [8,0,0,1.5,-3.5,3.25],[8,0,-1,1.5,-1.5,3.25]],
         "bonds":[[1,3,1],[1,2,2],[0,1,1]]}
        """);
    expect(results, 1, "{\"id\":\"\",\"ok\":false,\"error\":\"input\"}");
    expect(results, 2, "{\"id\":\"empty\",\"ok\":false,\"error\":\"molfile\"}");
    expect(results, 3, "{\"id\":\"missing\",\"ok\":false,\"error\":\"input\"}");
    expect(results, 4, "{\"id\":\"nonfinite\",\"ok\":false,\"error\":\"nonfinite\"}");
    expect(
        results,
        5,
        """
        {"id":"α","ok":true,
         "atoms":[[1,0,0,1,-2,-3],[6,13,0,2,-2,-3],[7,0,0,3,-2,-3]],
         "bonds":[[0,1,1],[1,2,3]]}
        """);
  }

  public static void main(String[] args) throws IOException {
    if (args.length == 1 && args[0].equals("--self-test")) {
      selfTest();
      System.out.println("CCD reader self-test passed");
      return;
    }
    if (args.length != 0) throw new IllegalArgumentException("CcdReader [--self-test]");
    var out = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8));
    System.setOut(System.err); // Keep any upstream diagnostics out of the JSON stream.
    stream(new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8)), out);
  }
}
