import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.io.*;

public class SpiroPairs {
  static StereoMolecule read(String s) {
    StereoMolecule m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static String observation(StereoMolecule m) {
    m.ensureHelperArrays(cHelperCIP);
    return m.getIDCode() + "\t" + (m.getChirality() >>> 16) + "\t" + m.getStereoCenterCount();
  }

  public static void main(String[] args) throws Exception {
    BufferedReader input = new BufferedReader(new InputStreamReader(System.in));
    String s;
    while ((s = input.readLine()) != null) {
      StereoMolecule m = read(s);
      String before = observation(m);
      String decoded = observation(new IDCodeParser().getCompactMolecule(m.getIDCode()));
      String written = IsomericSmilesCreator.createSmiles(m);
      System.out.println(
          s + "\t" + before + "\t" + decoded + "\t" + observation(read(written)) + "\t" + written);
    }
  }
}
