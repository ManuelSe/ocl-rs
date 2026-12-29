import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.io.RXNFileV3Creator;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Capture mapped centres and molecular identity independently on each RXN path. */
public final class CyclicRxn {
  private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();

  private record Part(
      String code,
      int chirality,
      List<List<Number>> atoms,
      List<List<Integer>> bonds,
      List<List<Integer>> stereo) {}

  private static Part observe(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var part =
        new Part(
            m.getIDCode(),
            m.getChirality(),
            new ArrayList<>(),
            new ArrayList<>(),
            new ArrayList<>());
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int tag = m.getAtomMapNo(i);
      part.atoms.add(
          List.of(
              tag,
              m.getAtomicNo(i),
              m.getImplicitHydrogens(i),
              m.getAtomCharge(i),
              m.getAtomMass(i),
              m.getAtomX(i),
              m.getAtomY(i),
              m.getAtomZ(i)));
      if (m.isAtomStereoCenter(i) || m.getAtomCIPParity(i) != 0)
        part.stereo.add(
            List.of(tag, m.getAtomCIPParity(i), m.getAtomESRType(i), m.isAtomStereoCenter(i) ? 1 : 0));
    }
    for (int i = 0; i < m.getAllBonds(); i++)
      part.bonds.add(
          List.of(
              m.getAtomMapNo(m.getBondAtom(0, i)),
              m.getAtomMapNo(m.getBondAtom(1, i)),
              m.getBondOrder(i),
              m.getBondCIPParity(i)));
    return part;
  }

  private static Reaction parse(String text, boolean tables) throws Exception {
    var reaction = new Reaction();
    if (!new RXNFileParser().parse(reaction, text, tables))
      throw new IllegalArgumentException("RXN rejected");
    return reaction;
  }

  private static void capture(JsonObject result, String path, Reaction r) {
    if (r.getReactants() != 1 || r.getProducts() != 1 || r.getCatalysts() != 0)
      throw new IllegalArgumentException("participants");
    result.add(path, JSON.toJsonTree(List.of(observe(r.getReactant(0)), observe(r.getProduct(0)))));
  }

  public static void main(String[] args) throws IOException {
    var out = System.out;
    System.setOut(System.err);
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    for (String line; (line = in.readLine()) != null; ) {
      var input = JSON.fromJson(line, JsonObject.class);
      var result = new JsonObject();
      result.add("id", input.get("id"));
      try {
        var r = parse(input.get("rxn").getAsString(), true);
        capture(result, "source", r);
        for (int v = 2; v <= 3; v++) {
          String text =
              v == 2 ? new RXNFileCreator(r).getRXNfile() : new RXNFileV3Creator(r).getRXNfile();
          result.addProperty("rxn" + v, text);
          capture(result, "table" + v, parse(text, true));
          capture(result, "embedded" + v, parse(text, false));
          String comment = text.lines().skip(3).findFirst().orElseThrow();
          if (!comment.startsWith(RXNFileCreator.RXN_CODE_TAG))
            throw new IllegalStateException("missing reaction code");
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
    if (out.checkError()) throw new IOException("capture incomplete");
  }
}
