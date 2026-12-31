import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public final class PubchemCentres {
  record Request(String id, String mol, int[] sites) {}
  static final Gson JSON = new Gson();

  private static String label(StereoMolecule m, int atom) {
    if (m.getAtomicNo(atom) != 6) throw new IllegalArgumentException("mapped element");
    return switch (m.getAtomCIPParity(atom)) {
      case Molecule.cAtomCIPParityRorM -> "R";
      case Molecule.cAtomCIPParitySorP -> "S";
      case Molecule.cAtomCIPParityNone -> "-";
      case Molecule.cAtomCIPParityProblem -> "?";
      default -> throw new IllegalStateException("parity");
    };
  }

  static Object observe(Request r) {
    var parser = new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP);
    StereoMolecule m = new StereoMolecule();
    if (!parser.parse(m,r.mol())) throw new IllegalArgumentException("molfile " + r.id());
    int[] map = parser.getHandleHydrogenMap();
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var can = new Canonizer(m);
    int[] graph = can.getGraphIndexes();
    var copy = new IDCodeParser().getCompactMolecule(can.getIDCode());
    copy.ensureHelperArrays(Molecule.cHelperCIP);
    List<Object> rows = new ArrayList<>();
    for (int a : r.sites()) {
      int i = map == null ? a : map[a];
      rows.add(List.of(a, label(m,i), label(copy,graph[i])));
    }
    return List.of(r.id(), rows);
  }

  public static void main(String[] args) throws Exception {
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    var output = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8));
    System.setOut(System.err);
    String line;
    while ((line=input.readLine()) != null) {
      var r = JSON.fromJson(line, Request.class);
      output.write(JSON.toJson(observe(r)));
      output.newLine();
    }
    output.flush();
  }
}
