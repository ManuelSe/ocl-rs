import static java.nio.charset.StandardCharsets.UTF_8;

import com.actelion.research.chem.*;
import com.google.gson.*;
import java.io.*;
import java.nio.*;
import java.nio.charset.*;
import java.util.*;

public class Runner {
  static final Gson JSON =
      new GsonBuilder()
          .setStrictness(Strictness.STRICT)
          .serializeNulls()
          .disableHtmlEscaping()
          .create();
  static final String VERSION = "2026.12.1";
  static final String SHA = "8b796f0e9e24d0e216baf42419806ed62f863ccf";
  static final int LIMIT = 65536;
  static final Set<String> OPS = Set.of("version", "inspect", "idcode", "decode", "batch");

  static String string(JsonObject o, String key) {
    var v = o.getAsJsonPrimitive(key);
    if (!v.isString()) throw new IllegalArgumentException();
    return v.getAsString();
  }

  static JsonObject envelope() {
    var out = new JsonObject();
    out.add("id", JsonNull.INSTANCE);
    out.add("op", JsonNull.INSTANCE);
    out.addProperty("schema", 1);
    out.add("warnings", new JsonArray());
    out.add("reference", JSON.toJsonTree(Map.of("version", VERSION, "sha", SHA)));
    return out;
  }

  static JsonObject fail(JsonObject out, String code) {
    var e = new JsonObject();
    e.addProperty("code", code);
    if (code.equals("parse_null")) e.add("javaReturn", JsonNull.INSTANCE);
    out.addProperty("status", "error");
    out.add("error", e);
    return out;
  }

  static StereoMolecule parse(String s) {
    return new SmilesParser(SmilesParser.MODE_NO_STACKTRACES).parseMolecule(s);
  }

  static JsonObject inspect(StereoMolecule m, boolean onlyCode) {
    m.ensureHelperArrays(Molecule.cHelperRings);
    var r = new JsonObject();
    r.addProperty("idcode", m.getIDCode());
    if (onlyCode) return r;
    int aromatic = 0;
    for (int i = 0; i < m.getBonds(); i++) if (m.isAromaticBond(i) && m.isRingBond(i)) aromatic++;
    r.addProperty("aromaticRingBonds", aromatic);
    r.addProperty("atoms", m.getAtoms());
    r.addProperty("allAtoms", m.getAllAtoms());
    r.addProperty("bonds", m.getAllBonds());
    var atoms = new JsonArray();
    for (int i = 0; i < m.getAllAtoms(); i++)
      atoms.add(
          JSON.toJsonTree(
              Map.of(
                  "z",
                  m.getAtomicNo(i),
                  "mass",
                  m.getAtomMass(i),
                  "charge",
                  m.getAtomCharge(i),
                  "radical",
                  m.getAtomRadical(i))));
    r.add("table", atoms);
    return r;
  }

  static JsonObject handle(JsonElement raw, boolean nested) {
    var out = envelope();
    try {
      var q = raw.getAsJsonObject();
      String id = string(q, "id");
      if (!id.matches("[A-Za-z0-9_.-]{1,64}")) return fail(out, "request");
      out.addProperty("id", id);
      String op = string(q, "op");
      if (!OPS.contains(op)) return fail(out, "operation");
      out.addProperty("op", op);
      if (q.size() != 5
          || !"1".equals(q.get("schema").toString())
          || q.getAsJsonObject("options").size() != 0) return fail(out, "request");
      JsonElement result;
      if (op.equals("batch")) {
        var rows = q.getAsJsonArray("input");
        if (nested || rows.isEmpty() || rows.size() > 64) return fail(out, "request");
        var answers = new JsonArray();
        for (var row : rows) answers.add(handle(row, true));
        result = answers;
      } else {
        var in = q.getAsJsonObject("input");
        if (op.equals("version")) {
          if (in.size() != 0) return fail(out, "request");
          result = out.get("reference");
        } else {
          boolean decode = op.equals("decode");
          String value = string(in, "value");
          if (in.size() != 2
              || value.length() > 4096
              || !string(in, "format").equals(decode ? "idcode" : "smiles"))
            return fail(out, "request");
          try {
            var m = decode ? new IDCodeParser().getCompactMolecule(value) : parse(value);
            if (m == null) return fail(out, "parse_null");
            result = inspect(m, op.equals("idcode"));
          } catch (RuntimeException e) {
            return fail(out, "chemistry");
          }
        }
      }
      out.addProperty("status", "ok");
      out.add("result", result);
      return out;
    } catch (RuntimeException e) {
      return fail(out, "request");
    }
  }

  static JsonObject read(byte[] line) {
    if (line.length > LIMIT) return fail(envelope(), "size");
    try {
      String s = UTF_8.newDecoder().decode(ByteBuffer.wrap(line)).toString();
      return handle(JSON.fromJson(s, JsonElement.class), false);
    } catch (CharacterCodingException e) {
      return fail(envelope(), "utf8");
    } catch (JsonParseException | StackOverflowError e) {
      return fail(envelope(), "json");
    }
  }

  public static void main(String[] args) throws Exception {
    var output = new PrintWriter(System.out, true, UTF_8);
    // Quarantine any incidental library output, including parser diagnostics.
    System.setOut(new PrintStream(OutputStream.nullOutputStream()));
    System.setErr(System.out);
    var input = new BufferedInputStream(System.in);
    var line = new ByteArrayOutputStream();
    for (int b; (b = input.read()) != -1; ) {
      if (b == '\n') {
        output.println(JSON.toJson(read(line.toByteArray())));
        line.reset();
      } else if (line.size() <= LIMIT) line.write(b);
    }
    if (line.size() > 0) output.println(JSON.toJson(read(line.toByteArray())));
  }
}
