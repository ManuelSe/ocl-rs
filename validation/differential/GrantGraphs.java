import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;

public class GrantGraphs {
  private static Object[] graph(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    Object[] atoms = new Object[m.getAllAtoms()];
    for (int i = 0; i < atoms.length; i++)
      atoms[i] = new Object[]{m.getAtomMapNo(i), m.getAtomLabel(i), m.getAtomCharge(i), m.getAtomMass(i)};
    int[][] bonds = new int[m.getAllBonds()][3];
    for (int j = 0; j < bonds.length; j++)
      bonds[j] = new int[]{m.getBondAtom(0, j), m.getBondAtom(1, j), m.getBondOrder(j)};
    return new Object[]{atoms,bonds};
  }

  private static Object[] observe(Reaction r) {
    List<Object> l = new ArrayList<>(), a = new ArrayList<>(), p = new ArrayList<>();
    for (int i = 0; i < r.getReactants(); i++) l.add(graph(r.getReactant(i)));
    for (int i = 0; i < r.getCatalysts(); i++) a.add(graph(r.getCatalyst(i)));
    for (int i = 0; i < r.getProducts(); i++) p.add(graph(r.getProduct(i)));
    return new Object[]{l,a,p};
  }

  public static void main(String[] args) throws Exception {
    Gson gson = new Gson();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = input.readLine()) != null;) {
      String[] row = line.split("\t", -1);
      List<Object> result = new ArrayList<>();
      result.add(Integer.parseInt(row[0]));
      try {
        var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
        parser.setRandomSeed(19);
        var r = parser.parseReaction(row[1]);
        result.add(observe(r));
        for (int extra : new int[]{0, ReactionEncoder.RETAIN_REACTANT_AND_PRODUCT_ORDER}) {
          String text = ReactionEncoder.encode(r, false, ReactionEncoder.INCLUDE_ALL | extra);
          result.add(observe(ReactionEncoder.decode(text, false)));
        }
        result.add(observe(r));
      } catch (Exception | AssertionError ex) {
        result.add(ex.getClass().getSimpleName());
      }
      System.out.println(gson.toJson(result));
    }
  }
}
