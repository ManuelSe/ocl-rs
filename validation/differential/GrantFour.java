import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

class GrantFour {
  static Reaction parse(String input) throws Exception {
    var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(19);
    return parser.parseReaction(input);
  }

  static String role(Reaction rxn, boolean right) {
    var sites = new TreeMap<Integer, String>();
    int count = right ? rxn.getProducts() : rxn.getReactants();
    for (int i = 0; i < count; i++) {
      var m = right ? rxn.getProduct(i) : rxn.getReactant(i);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (int a = 0; a < m.getAtoms(); a++) {
        int map = m.getAtomMapNo(a);
        if (map == 0) continue;
        String entry = map + ":" + m.getAtomLabel(a);
        if (m.getAtomicNo(a) == 6 && m.getConnAtoms(a) == 4) {
          int[] neighbors = {
            m.getConnAtom(a, 0), m.getConnAtom(a, 1), m.getConnAtom(a, 2), m.getConnAtom(a, 3)
          };
          Arrays.sort(neighbors);
          entry += ":" + m.getAtomParity(a) + ":" + m.getImplicitHydrogens(a);
          for (int j : neighbors) entry += ":" + m.getAtomMapNo(j);
        }
        if (sites.put(map, entry) != null) throw new IllegalStateException("duplicate map");
      }
    }
    return String.join(",", sites.values());
  }

  static String both(Reaction r) {
    return role(r, false) + "\t" + role(r, true);
  }

  static String failure(Throwable ex) {
    return "!" + ex.getClass().getSimpleName();
  }

  static String decoded(String code, boolean coords) {
    try {
      return both(ReactionEncoder.decode(code, coords));
    } catch (RuntimeException | AssertionError ex) {
      return failure(ex) + "\t" + failure(ex);
    }
  }

  public static void main(String[] args) throws Exception {
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var output =
        new PrintWriter(
            new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    int all = ReactionEncoder.INCLUDE_ALL;
    int maps = ReactionEncoder.INCLUDE_MAPPING;
    for (String line; (line = input.readLine()) != null; ) {
      String[] row = line.split("\t", -1);
      if (row.length != 2) throw new IllegalArgumentException();
      StringJoiner record = new StringJoiner("\t");
      record.add(row[0]);
      try {
        record.add(both(parse(row[1])));
      } catch (Exception | AssertionError ex) {
        record.add(failure(ex)).add(failure(ex));
      }
      for (int mode :
          new int[] {all, all | ReactionEncoder.RETAIN_REACTANT_AND_PRODUCT_ORDER, maps}) {
        String code;
        Reaction r;
        try {
          r = parse(row[1]);
          code = ReactionEncoder.encode(r, false, mode);
          if (code == null) throw new IllegalStateException("empty reaction");
        } catch (Exception | AssertionError ex) {
          for (int i = 0; i < (mode == maps ? 6 : 4); i++) record.add(failure(ex));
          continue;
        }
        try {
          record.add(both(r));
        } catch (RuntimeException | AssertionError ex) {
          record.add(failure(ex)).add(failure(ex));
        }
        record.add(decoded(code, false));
        if (mode == maps) record.add(decoded(code, true));
      }
      output.println(record);
    }
    if (output.checkError()) throw new IOException("output");
  }
}
