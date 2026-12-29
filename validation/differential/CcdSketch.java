import com.actelion.research.chem.*;
import com.actelion.research.chem.coords.CoordinateInventor;
import com.actelion.research.util.Sketch;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Generate the original drawings once, then replay exactly the same bytes on each reader. */
public final class CcdSketch {
  private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();

  private record Snapshot(
      String code,
      int chirality,
      List<String> atoms,
      List<String> edges,
      List<String> parity,
      List<String> esr,
      List<String> valences,
      List<Integer> problems) {}

  private static Snapshot observe(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var atoms = new ArrayList<String>();
    var edges = new ArrayList<String>();
    var parity = new ArrayList<String>();
    var esr = new ArrayList<String>();
    var valences = new ArrayList<String>();
    var problems = new ArrayList<Integer>();
    for (int a = 0; a < m.getAllAtoms(); a++) {
      atoms.add(
          m.getAtomicNo(a)
              + ":"
              + m.getAtomMass(a)
              + ":"
              + m.getAtomCharge(a)
              + ":"
              + m.getAtomRadical(a)
              + ":"
              + m.getAtomMapNo(a));
      if (m.getAtomParity(a) != Molecule.cAtomParityNone)
        parity.add(a + ":" + m.getAtomParity(a) + ":" + m.isAtomParityPseudo(a));
      if (m.getAtomParity(a) == Molecule.cAtomParity1
          || m.getAtomParity(a) == Molecule.cAtomParity2)
        esr.add(a + ":" + m.getAtomESRType(a) + ":" + m.getAtomESRGroup(a));
      if (m.getAtomAbnormalValence(a) != -1) valences.add(a + ":" + m.getAtomAbnormalValence(a));
      if (m.getStereoProblem(a)) problems.add(a);
    }
    for (int b = 0; b < m.getAllBonds(); b++) {
      int i = m.getBondAtom(0, b), j = m.getBondAtom(1, b);
      edges.add(Math.min(i, j) + ":" + Math.max(i, j) + ":" + m.getBondTypeSimple(b));
      if (m.getBondParity(b) != Molecule.cBondParityNone)
        parity.add(
            "b"
                + Math.min(i, j)
                + "-"
                + Math.max(i, j)
                + ":"
                + m.getBondParity(b)
                + ":"
                + m.isBondParityPseudo(b));
    }
    Collections.sort(edges);
    Collections.sort(parity);
    return new Snapshot(
        m.getIDCode(), m.getChirality(), atoms, edges, parity, esr, valences, problems);
  }

  private static void encode(JsonObject row, JsonObject result) {
    var m = new StereoMolecule();
    var parser = new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP);
    if (!parser.parse(m, row.get("mol").getAsString())) throw new IllegalArgumentException("parse");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    result.addProperty("source", m.getIDCode());
    boolean large = row.get("large").getAsBoolean();
    var inventor = new CoordinateInventor(large ? 0 : CoordinateInventor.MODE_DEFAULT);
    inventor.setRandomSeed(302);
    inventor.invent(m);
    // Re-perceive from the actual wedges and planar coordinates, without cached 3D parities.
    m.invalidateHelperArrays(Molecule.cHelperBitsStereo);
    result.add("drawing", JSON.toJsonTree(observe(m)));
    byte[] bytes = Objects.requireNonNull(Sketch.createSketchFromMol(m));
    result.addProperty("wire", Base64.getEncoder().encodeToString(bytes));
  }

  public static void main(String[] args) throws Exception {
    boolean encode = args[0].equals("encode");
    if (!encode && !args[0].equals("decode")) throw new IllegalArgumentException();
    var out = System.out;
    System.setOut(System.err);
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    String line;
    while ((line = in.readLine()) != null) {
      var input = JSON.fromJson(line, JsonObject.class);
      var result = new JsonObject();
      result.add("id", input.get("id"));
      try {
        if (encode) encode(input, result);
        else if (input.has("error")) result.addProperty("error", "noWire");
        else {
          var molecule = new StereoMolecule();
          if (!Sketch.createMolFromSketchBuffer(
              molecule, Base64.getDecoder().decode(input.get("wire").getAsString())))
            throw new IllegalArgumentException("read");
          result.add("restored", JSON.toJsonTree(observe(molecule)));
          // The reader requests cHelperAll, which includes tetrahedral nitrogen.
          molecule.invalidateHelperArrays(Molecule.cHelperBitsStereo);
          result.add("cip", JSON.toJsonTree(observe(molecule)));
        }
      } catch (RuntimeException | AssertionError e) {
        result.addProperty("error", e.getClass().getName());
        e.printStackTrace(System.err);
      }
      out.println(JSON.toJson(result));
    }
  }
}
