import com.actelion.research.chem.IsomericSmilesCreator;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.TreeMap;

public class GrantAlkenes {
  private static Reaction parse(String s) throws Exception {
    var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(19);
    return parser.parseReaction(s);
  }

  private static int outer(StereoMolecule m, int a, int b) {
    if (m.getAtomicNo(a) != 6 || m.getConnAtoms(a) != 2 || m.getImplicitHydrogens(a) != 1)
      return 0;
    int n = m.getConnAtom(a, m.getConnAtom(a, 0) == b ? 1 : 0);
    return m.getAtomMapNo(n);
  }

  private static String role(Reaction r, boolean product) {
    int size = product ? r.getProducts() : r.getReactants();
    var result = new TreeMap<String,String>();
    for (int i = 0; i < size; i++) {
      var m = product ? r.getProduct(i) : r.getReactant(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (int j = 0; j < m.getBonds(); j++) {
        if (m.getBondOrder(j) != 2 || m.isRingBond(j)) continue;
        int x = m.getBondAtom(0, j);
        int y = m.getBondAtom(1, j);
        int a = m.getAtomMapNo(x);
        int b = m.getAtomMapNo(y);
        if (a == 0 || b == 0) continue;
        int l = outer(m, x, y);
        int h = outer(m, y, x);
        if (l == 0 || h == 0) continue;
        String key = a < b ? a + ":" + b : b + ":" + a;
        String side = a < b ? l + ":" + h : h + ":" + l;
        String entry = key + ":" + side + ":" + m.getBondParity(j) + ":" + m.getBondCIPParity(j);
        if (result.put(key, entry) != null) throw new IllegalStateException("duplicate");
      }
    }
    return String.join(",", result.values());
  }

  private static String both(Reaction r) {
    return role(r, false) + "\t" + role(r, true);
  }

  public static void main(String[] args) throws Exception {
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = in.readLine()) != null;) {
      String[] row = line.split("\t", -1);
      String s = row[1];
      if (s.indexOf('!') >= 0) throw new IllegalArgumentException("alphabet");
      String inverted = s.replace('/', '!').replace('\\', '/').replace('!', '\\');
      StringBuilder obs = new StringBuilder(row[0]);
      try {
        for (String input : new String[]{s, inverted}) {
          var r = parse(input);
          obs.append("\t" + both(r));
          obs.append("\t" + both(parse(IsomericSmilesCreator.createReactionSmiles(r))));
        }
      } catch (Exception | AssertionError ex) {
        obs.append("\t!").append(ex.getClass().getSimpleName());
      }
      System.out.println(obs);
    }
  }
}
