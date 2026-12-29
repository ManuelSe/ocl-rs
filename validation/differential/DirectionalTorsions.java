import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.conf.TorsionDB;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Count directional access separately from the statistical fit of the stored COD peaks. */
public class DirectionalTorsions {
  static void check(boolean ok, String text) {
    if (!ok) throw new AssertionError(text);
  }

  static List<String> read(String part) throws Exception {
    try (var in = TorsionDB.class.getResourceAsStream("/resources/cod/torsion" + part + ".txt")) {
      return new String(in.readAllBytes(), StandardCharsets.UTF_8).lines().toList();
    }
  }

  static void lookup(String id, boolean expected) {
    var a = TorsionDB.getTorsions(id);
    var b = TorsionDB.getTorsionFrequencies(id);
    var c = TorsionDB.getTorsionRanges(id);
    var d = TorsionDB.getTorsionBinCounts(id);
    check(
        (a != null) == expected
            && (b != null) == expected
            && (c != null) == expected
            && (d != null) == expected,
        id);
    if (expected) check(a.length == b.length && b.length == c.length && d.length == 72, id);
  }

  static void audit(int span, boolean reverse) throws Exception {
    TorsionDB.initialize(TorsionDB.MODE_ANGLES, span);
    TorsionDB.initialize(TorsionDB.MODE_BINS);
    var ids = read("ID");
    var keys = new HashSet<>(ids);
    check(ids.size() == 7382 && keys.size() == ids.size(), "identifiers");
    int pairs = 0, fallback = 0, missing = 0;
    for (String id : ids) {
      String alt =
          switch (id.charAt(id.length() - 1)) {
            case '<' -> ">";
            case '>' -> "<";
            case '-' -> "+";
            case '+' -> "-";
            default -> "";
          };
      if (alt.isEmpty()) {
        lookup(id, true);
        continue;
      }
      String other = id.substring(0, id.length() - 1) + alt;
      boolean positive = alt.equals("<") || alt.equals("-");
      boolean present = keys.contains(other);
      if (present) {
        if (positive) pairs++;
      } else if (positive) fallback++;
      else missing++;
      if (!reverse) lookup(id, true);
      lookup(other, positive || present);
      if (reverse) lookup(id, true);
    }
    System.out.println("pairs=" + pairs + " synthesized=" + fallback + " absent=" + missing);
    check(pairs == 1068 && fallback == 323 && missing == 227, "direction counts");
  }

  static void examples() {
    Set<String> seen = new HashSet<>();
    for (String atom : new String[] {"F", "Cl", "Br"})
      for (boolean inverse : new boolean[] {false, true}) {
        String previous = null;
        for (boolean reverse : new boolean[] {false, true}) {
          String stereo = reverse == inverse ? "@" : "@@";
          String s = reverse ? atom + "C[C" + stereo + "H](N)C" : "C[C" + stereo + "H](N)C" + atom;
          var p = new SmilesParser();
          p.setRandomSeed(19);
          var m = p.parseMolecule(s);
          m.ensureHelperArrays(Molecule.cHelperCIP);
          var g = new ConformerGenerator(1, null, false);
          check(
              g.initializeConformers(m, ConformerGenerator.STRATEGY_PURE_RANDOM, 400, false)
                  && g.getRotatableBonds().length == 1,
              s);
          var b = g.getRotatableBonds()[0];
          int[] expected = reverse ? new int[] {3, 2, 1, 0} : new int[] {2, 1, 3, 4};
          check(Arrays.equals(expected, b.getTorsionAtoms()), s);
          String key = b.getTorsionID();
          check(key.endsWith(inverse ? "<" : ">"), s);
          boolean hit = TorsionDB.getTorsions(key) != null;
          check(hit == (inverse && !atom.equals("F")), s);
          String result =
              key
                  + " "
                  + hit
                  + " "
                  + Arrays.toString(b.getDefaultTorsions())
                  + " "
                  + Arrays.toString(b.getDefaultFrequencies());
          if (reverse) check(result.equals(previous), s);
          else check(seen.add(key), s);
          previous = result;
          System.out.println(s + " " + result);
        }
      }
  }

  public static void main(String[] args) throws Exception {
    if (args.length == 0) examples();
    else audit(Integer.parseInt(args[0]), args.length == 2);
  }
}
