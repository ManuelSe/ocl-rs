import com.actelion.research.chem.IsomericSmilesCreator;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.TreeMap;

/** Read only input row IDs and reaction strings. No expected sites are supplied. */
public class GrantStereo {
  private static Reaction parse(String s, int mode) throws Exception {
    var p = new SmilesParser(mode);
    p.setRandomSeed(19);
    return p.parseReaction(s);
  }

  private static String role(Reaction rxn, boolean product) {
    var atoms = new TreeMap<Integer,String>();
    int count = product ? rxn.getProducts() : rxn.getReactants();
    for (int i = 0; i < count; i++) {
      StereoMolecule m = product ? rxn.getProduct(i) : rxn.getReactant(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (int a = 0; a < m.getAtoms(); a++) {
        int key = m.getAtomMapNo(a);
        if (key == 0) continue;
        String item = key + ":" + m.getAtomLabel(a);
        if (m.getAtomicNo(a) == 6 && m.getConnAtoms(a) == 3) {
          int[] order = new int[3];
          for (int j = 0; j < 3; j++) order[j] = m.getConnAtom(a,j);
          Arrays.sort(order);
          item += ":" + m.getAtomParity(a) + ":" + m.getImplicitHydrogens(a);
          for (int j : order) item += ":" + m.getAtomMapNo(j);
        }
        if (atoms.put(key,item) != null) throw new IllegalStateException("duplicate");
      }
    }
    return String.join(",", atoms.values());
  }

  private static String both(Reaction r) {
    return role(r,false) + "\t" + role(r,true);
  }

  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in,StandardCharsets.US_ASCII));
    for (String line; (line = reader.readLine()) != null;) {
      String[] row = line.split("\t",-1);
      if (row.length != 2) throw new IllegalArgumentException("input");
      String phase = "parse";
      StringBuilder out = new StringBuilder(row[0]);
      try {
        var rxn = parse(row[1], SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
        phase = "original";
        out.append("\t" + both(rxn));
        phase = "export";
        var smiles = IsomericSmilesCreator.createReactionSmiles(rxn);
        phase = "reparse";
        out.append("\t" + both(parse(smiles, SmilesParser.MODE_SINGLE_DOT_SEPARATOR)));
        phase = "default";
        out.append("\t" + both(parse(row[1],0)));
      } catch (Exception | AssertionError e) {
        out.append("\t!").append(phase).append(":").append(e.getClass().getSimpleName());
      }
      System.out.println(out);
    }
  }
}
