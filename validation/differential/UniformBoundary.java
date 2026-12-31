import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Check unsupported inputs on both builds and the full V2000 state on the candidate. */
public class UniformBoundary {
  private static void require(boolean value) {
    if (!value) throw new AssertionError();
  }

  private static void state(StereoMolecule m, boolean absolute) {
    m.ensureHelperArrays(cHelperCIP);
    require(m.getChirality() == (absolute ? cChiralityKnownEnantiomer : cChiralityRacemic));
    require(m.getStereoCenterCount() == 6);
    for (int atom = 0; atom < m.getAtoms(); atom++) {
      if (m.getAtomicNo(atom) == 6) {
        require(m.isAtomStereoCenter(atom) && !m.isAtomParityPseudo(atom));
        require(m.getAtomESRType(atom) == (absolute ? cESRTypeAbs : cESRTypeAnd));
      }
    }
  }

  private static void v2000(StereoMolecule source) throws Exception {
    String[] lines = new MolfileCreator(source).getMolfile().split("\n", -1);
    for (int flag = 0; flag <= 1; flag++) {
      lines[3] = lines[3].substring(0, 12) + "  " + flag + lines[3].substring(15);
      var m = new StereoMolecule();
      var p = new MolfileParser();
      require(p.parse(m, String.join("\n", lines)));
      require(p.isChiralFlagSet() == (flag == 1));
      state(m, flag == 1);
      String id = m.getIDCode();
      var copy = new StereoMolecule(m);
      state(copy, flag == 1);
      require(id.equals(copy.getIDCode()));
      m.invalidateHelperArrays(cHelperAll);
      state(m, flag == 1);
      require(id.equals(m.getIDCode()));
      var back = new IDCodeParser().getCompactMolecule(id);
      state(back, flag == 1);
      require(id.equals(back.getIDCode()));
    }
  }

  public static void main(String[] args) throws Exception {
    var p = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    var input = new java.io.BufferedReader(new java.io.InputStreamReader(System.in));
    int checked = 0;
    for (String row; (row = input.readLine()) != null; ) {
      var parts = row.split(" ");
      p.setRandomSeed(19);
      var m = p.parseMolecule(parts[1]);
      switch (parts[0]) {
        case "frag":
          m.setFragment(true);
          break;
        case "esr":
          m.setAtomESR(1, cESRTypeAnd, 0);
          break;
        case "or":
          m.setAtomESR(1, cESRTypeOr, 0);
          break;
        case "unknown":
          m.setAtomConfigurationUnknown(1, true);
          break;
        case "v2000":
          if (args.length == 1) v2000(m);
          checked++;
          continue;
      }
      m.ensureHelperArrays(cHelperCIP);
      System.out.println(
          row
              + " "
              + m.getChirality()
              + " "
              + m.getStereoCenterCount()
              + " "
              + m.getIDCode()
              + " "
              + IsomericSmilesCreator.createSmiles(m));
    }
    require(checked == 12);
  }
}
