import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;

class RelativeChains {
  static StereoMolecule parse(String text) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(42);
    return parser.parseMolecule(text);
  }

  static String code(StereoMolecule m, int n, int group, int type, boolean warm) {
    if (warm) m.ensureHelperArrays(Molecule.cHelperCIP);
    for (int i = 0; i < n; i++) {
      if ((group & (1 << i)) != 0) m.setAtomESR(2 * i + 1, type, 0);
    }
    if (warm) m.ensureHelperArrays(Molecule.cHelperCIP);
    return new Canonizer(m).getIDCode();
  }

  public static void main(String[] args) throws Exception {
    var out =
        new PrintWriter(
            new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = input.readLine()) != null; ) {
      String[] fields = line.split(" ");
      int n = Integer.parseInt(fields[0]);
      int group = Integer.parseInt(fields[1]);
      int type = fields[2].equals("AND") ? Molecule.cESRTypeAnd : Molecule.cESRTypeOr;
      String smiles = fields[3];
      var m = parse(smiles);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      int flags = 0;
      for (int i = 0; i < n; i++) if (m.isAtomStereoCenter(2 * i + 1)) flags |= 1 << i;
      String raw = code(parse(smiles), n, group, type, false);
      String warm = code(m, n, group, type, true);
      out.println(line + "\t" + flags + "\t" + raw + "\t" + warm);
    }
    if (out.checkError()) throw new IOException("incomplete chain capture");
  }
}
