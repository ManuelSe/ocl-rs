import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;

public class StereoExchange {
  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    for (String line; (line = reader.readLine()) != null; ) {
      var m = parser.parseMolecule(line);
      if (m == null) throw new IOException("parse failed");
      String code = m.getIDCode();
      var restored = new IDCodeParser().getCompactMolecule(code);
      System.out.println(line + "\t" + code + "\t"
          + new IsomericSmilesCreator(m).getSmiles() + "\t"
          + new IsomericSmilesCreator(restored).getSmiles());
    }
  }
}
