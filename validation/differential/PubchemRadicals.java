import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public final class PubchemRadicals {
  record Request(String id, String mol) {}

  public static void main(String[] args) throws Exception {
    Gson json = new Gson();
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    PrintStream out = System.out;
    System.setOut(System.err);
    String line;
    while ((line = in.readLine()) != null) {
      var request = json.fromJson(line, Request.class);
      var parser = new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP);
      var m = new StereoMolecule();
      if (!parser.parse(m, request.mol())) throw new IllegalArgumentException(request.id());
      int[] map = parser.getHandleHydrogenMap();
      int[] values = new int[m.getAllAtoms()];
      for (int i = 0; i < values.length; i++) {
        values[i] = switch (m.getAtomRadical(map == null ? i : map[i])) {
          case 0 -> 0;
          case Molecule.cAtomRadicalStateS -> 1;
          case Molecule.cAtomRadicalStateD -> 2;
          case Molecule.cAtomRadicalStateT -> 3;
          default -> throw new IllegalArgumentException("radical state");
        };
      }
      out.println(json.toJson(List.of(request.id(), values)));
    }
  }
}
