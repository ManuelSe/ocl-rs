import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Base64;

class SpiroFiles {
  static String ascii(String data) {
    return Base64.getEncoder().encodeToString(data.getBytes(StandardCharsets.US_ASCII));
  }

  static void structure(StereoMolecule mol) {
    mol.ensureHelperArrays(cHelperCIP);
    System.out.print(
        "\t"
            + mol.getIDCode()
            + "\t"
            + (mol.getChirality() >>> 16)
            + "\t"
            + mol.getStereoCenterCount());
  }

  public static void main(String[] args) throws Exception {
    BufferedReader in =
        new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String s; (s = in.readLine()) != null; ) {
      System.out.print(s);
      for (boolean v3 : new boolean[] {false, true}) {
        SmilesParser parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
        parser.setRandomSeed(19);
        StereoMolecule m = parser.parseMolecule(s);
        if (args.length == 1 && args[0].equals("decoded"))
          m = new IDCodeParser().getCompactMolecule(m.getIDCode());
        structure(m);
        String block =
            v3 ? new MolfileV3Creator(m).getMolfile() : new MolfileCreator(m).getMolfile();
        System.out.print("\t" + ascii(block));
        structure(m);
        structure(new MolfileParser().getCompactMolecule(block));
      }
      System.out.println();
    }
  }
}
