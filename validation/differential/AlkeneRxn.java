import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.*;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Observe both mapped geometry and Java CIP assignments on external 2D RXN records. */
public final class AlkeneRxn {
  private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();

  private static Reaction parse(String text, boolean forceTables) throws Exception {
    var r = new Reaction();
    if (!new RXNFileParser().parse(r, text, forceTables))
      throw new IllegalArgumentException("RXN rejected");
    return r;
  }

  private record Part(List<List<Number>> atoms, List<List<Integer>> bonds) {}

  private static List<Part> side(Reaction r, boolean left) {
    var result = new ArrayList<Part>();
    for (int i = 0; i < (left ? r.getReactants() : r.getProducts()); i++) {
      var m = left ? r.getReactant(i) : r.getProduct(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      var part = new Part(new ArrayList<>(), new ArrayList<>());
      for (int a = 0; a < m.getAllAtoms(); a++)
        part.atoms.add(
            List.of(
                m.getAtomMapNo(a),
                m.getAtomicNo(a),
                m.getImplicitHydrogens(a),
                m.getAtomCharge(a),
                m.getAtomMass(a),
                m.getAtomX(a),
                m.getAtomY(a),
                m.getAtomZ(a)));
      for (int b = 0; b < m.getAllBonds(); b++)
        part.bonds.add(
            List.of(
                m.getAtomMapNo(m.getBondAtom(0, b)),
                m.getAtomMapNo(m.getBondAtom(1, b)),
                m.getBondOrder(b),
                m.getBondCIPParity(b)));
      result.add(part);
    }
    return result;
  }

  private static void capture(JsonObject result, String key, Reaction r) {
    if (r.getCatalysts() != 0) throw new IllegalStateException("unexpected catalyst");
    result.add(key, JSON.toJsonTree(List.of(side(r, true), side(r, false))));
  }

  public static void main(String[] args) throws IOException {
    var out = System.out;
    System.setOut(System.err);
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    String line;
    while ((line = in.readLine()) != null) {
      var input = JSON.fromJson(line, JsonObject.class);
      var result = new JsonObject();
      result.add("id", input.get("id"));
      try {
        var r = parse(input.get("rxn").getAsString(), true);
        capture(result, "source", r);
        for (int v = 2; v <= 3; v++) {
          var text =
              v == 2 ? new RXNFileCreator(r).getRXNfile() : new RXNFileV3Creator(r).getRXNfile();
          result.addProperty("rxn" + v, text);
          String comment = text.lines().skip(3).findFirst().orElseThrow();
          if (!comment.startsWith(RXNFileCreator.RXN_CODE_TAG))
            throw new IllegalStateException("missing RXN comment");
          capture(result, "table" + v, parse(text, true));
          capture(result, "embedded" + v, parse(text, false));
          String code = comment.substring(RXNFileCreator.RXN_CODE_TAG.length());
          capture(result, "code" + v, ReactionEncoder.decode(code, false));
        }
        capture(result, "after", r);
      } catch (Exception | AssertionError e) {
        result.addProperty("error", e.getClass().getSimpleName());
        e.printStackTrace(System.err);
      }
      out.println(JSON.toJson(result));
    }
  }
}
