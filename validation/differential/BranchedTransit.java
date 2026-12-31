import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public class BranchedTransit {
  static String neighbors(StereoMolecule m, int a, int b) {
    if (m.getAtomicNo(a) != 6) return null;
    int[] ids = new int[m.getConnAtoms(a) - 1];
    int k = 0;
    for (int i = 0; i < m.getConnAtoms(a); i++) {
      int j = m.getConnAtom(a, i);
      if (j != b) ids[k++] = j;
    }
    if (k < 1 || k > 2 || m.getImplicitHydrogens(a) != 2 - k) return null;
    Arrays.sort(ids);
    return m.getAtomMapNo(ids[0]) + ":" + (k == 1 ? 0 : m.getAtomMapNo(ids[1]));
  }

  static String role(Reaction r, boolean right) {
    var result = new TreeMap<String, String>();
    int count = right ? r.getProducts() : r.getReactants();
    for (int i = 0; i < count; i++) {
      var m = right ? r.getProduct(i) : r.getReactant(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (int j = 0; j < m.getBonds(); j++) {
        if (m.getBondOrder(j) != 2 || m.isRingBond(j)) continue;
        int x = m.getBondAtom(0, j), y = m.getBondAtom(1, j);
        int a = m.getAtomMapNo(x), b = m.getAtomMapNo(y);
        if (a == 0 || b == 0) continue;
        String l = neighbors(m, x, y), h = neighbors(m, y, x);
        if (l == null || h == null) continue;
        String key = Math.min(a, b) + ":" + Math.max(a, b);
        String row = key + ":" + (a < b ? l + ":" + h : h + ":" + l) + ":" + m.getBondParity(j);
        if (result.put(key, row) != null) throw new IllegalArgumentException("duplicate");
      }
    }
    return String.join(";", result.values());
  }

  static String both(Reaction r) {
    return role(r, false) + "\t" + role(r, true);
  }

  static Reaction parse(String s) throws Exception {
    var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(19);
    return parser.parseReaction(s);
  }

  static String stage(String input, int mode) {
    try {
      var r = parse(input);
      if (mode == 0) return both(r);
      if (mode == 1) return both(parse(IsomericSmilesCreator.createReactionSmiles(r)));
      int flags = mode == 2 ? ReactionEncoder.INCLUDE_ALL : ReactionEncoder.INCLUDE_MAPPING;
      String code = ReactionEncoder.encode(r, false, flags);
      return both(ReactionEncoder.decode(code, mode == 4));
    } catch (Exception | AssertionError ex) {
      String e = "!" + ex.getClass().getSimpleName();
      return e + "\t" + e;
    }
  }

  public static void main(String[] args) throws Exception {
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out =
        new PrintWriter(
            new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    for (String line; (line = in.readLine()) != null; ) {
      String[] s = line.split("\t", -1);
      if (s.length != 2) throw new IllegalArgumentException();
      String swapped = s[1].replace('/', '~').replace('\\', '/').replace('~', '\\');
      StringJoiner record = new StringJoiner("\t");
      record.add(s[0]);
      for (String input : new String[] {s[1], swapped})
        for (int mode = 0; mode < 5; mode++) record.add(stage(input, mode));
      out.println(record);
    }
    if (out.checkError()) throw new IOException();
  }
}
