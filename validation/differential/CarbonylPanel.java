import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.FunctionalGroupClassifier;
import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.StringJoiner;

class CarbonylPanel {
  private static String read(String text, boolean reverse) {
    try {
      StereoMolecule m = new StereoMolecule();
      if (!new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP).parse(m, text)) return "!parse";
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      if (reverse) {
        int n = m.getAtoms();
        for (int i = 0; i < n / 2; i++) m.swapAtoms(i, n - 1 - i);
      }
      var f = new FunctionalGroupClassifier(m);
      var values = new StringJoiner(",", "[", "]");
      f.getFunctionGroupCountMap()
          .forEach(
              (code, count) -> {
                if (code >= 0x280 && code <= 0x29f) values.add("[" + code + "," + count + "]");
              });
      return values.toString();
    } catch (RuntimeException | AssertionError ex) {
      return "!" + ex.getClass().getName();
    }
  }

  public static void main(String[] args) throws Exception {
    try (var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
        var out = new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.UTF_8))) {
      for (String line; (line = in.readLine()) != null; ) {
        var record = JsonParser.parseString(line).getAsJsonObject();
        String text = record.get("mol").getAsString();
        out.write(
            record.get("id").getAsString()
                + "\t"
                + read(text, false)
                + "\t"
                + read(text, true)
                + "\n");
      }
    }
  }
}
