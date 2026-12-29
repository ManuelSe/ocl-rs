import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.*;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public final class CcdRxn {
  private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();

  private static Reaction parse(String text, boolean forceTables) throws Exception {
    var r = new Reaction();
    if (!new RXNFileParser().parse(r, text, forceTables))
      throw new IllegalArgumentException("RXN rejected");
    return r;
  }

  private record Atom(
      int map,
      int element,
      int mass,
      int charge,
      int implicit,
      int explicit,
      int cip,
      int group,
      List<int[]> edges,
      double[] xyz) {}

  private static List<List<Atom>> side(Reaction r, boolean reactant) {
    var result = new ArrayList<List<Atom>>();
    for (int i = 0; i < (reactant ? r.getReactants() : r.getProducts()); i++) {
      var m = reactant ? r.getReactant(i) : r.getProduct(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      var part = new ArrayList<Atom>();
      for (int a = 0; a < m.getAllAtoms(); a++) {
        if (m.getAtomicNo(a) == 1) {
          if (m.getAtomMapNo(a) != 0
              || m.getAtomMass(a) != 0
              || m.getAtomCharge(a) != 0
              || m.getAllConnAtoms(a) != 1
              || m.getConnBondOrder(a, 0) != 1) throw new IllegalStateException("hydrogen");
          continue;
        }
        int hydrogens = 0;
        var edges = new ArrayList<int[]>();
        for (int n = 0; n < m.getAllConnAtoms(a); n++) {
          int b = m.getConnAtom(a, n);
          if (m.getAtomicNo(b) == 1) hydrogens++;
          else edges.add(new int[] {m.getAtomMapNo(b), m.getConnBondOrder(a, n)});
        }
        part.add(
            new Atom(
                m.getAtomMapNo(a),
                m.getAtomicNo(a),
                m.getAtomMass(a),
                m.getAtomCharge(a),
                m.getImplicitHydrogens(a),
                hydrogens,
                m.getAtomCIPParity(a),
                m.getAtomESRType(a),
                edges,
                new double[] {m.getAtomX(a), m.getAtomY(a), m.getAtomZ(a)}));
      }
      result.add(part);
    }
    return result;
  }

  private static void capture(JsonObject result, String key, Reaction r) {
    result.add(key, JSON.toJsonTree(List.of(side(r, true), side(r, false))));
  }

  public static void main(String[] args) throws Exception {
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
          var s =
              v == 2 ? new RXNFileCreator(r).getRXNfile() : new RXNFileV3Creator(r).getRXNfile();
          String comment = s.lines().skip(3).findFirst().orElseThrow();
          if (!comment.startsWith(RXNFileCreator.RXN_CODE_TAG))
            throw new IllegalStateException("missing RXN comment");
          try {
            capture(
                result,
                "code" + v,
                ReactionEncoder.decode(
                    comment.substring(RXNFileCreator.RXN_CODE_TAG.length()), false));
          } catch (Exception | AssertionError e) {
            result.addProperty("code" + v, e.getClass().getSimpleName());
          }
          for (boolean tables : new boolean[] {true, false}) {
            String path = (tables ? "table" : "embedded") + v;
            try {
              capture(result, path, parse(s, tables));
            } catch (Exception | AssertionError e) {
              result.addProperty(path, e.getClass().getSimpleName());
            }
          }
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
