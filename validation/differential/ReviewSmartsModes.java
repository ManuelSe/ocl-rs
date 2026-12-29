import static com.actelion.research.chem.SmilesParser.*;

import com.actelion.research.chem.*;
import java.util.*;

public class ReviewSmartsModes {
  // Independent hit sets. Restrict to neutral, aliphatic targets with normal valences.
  static final String PRIMARY = "CN NC1CC1 NC1=CC1 NC1(C)CC1 NCC1CC1";
  static final String OH = "OC1CC1 OC1=CC1 CO OC1CCC1";
  static final String N_RING = "NC1CC1 CNC1CC1 NC1=CC1 NC1(C)CC1";
  static final String BOTH_RING = N_RING + " OC1CC1 OC1=CC1";
  static final String N_OR_O_H = PRIMARY + " CNC CNC1CC1 N1CC1 NNC " + OH;
  static final String TARGETS =
      N_OR_O_H
          + " CN(C)C CN(C)C1CC1 COC1CC1 COC1=CC1 N.C1CC1 CN1CC1 N COC NN.C O O.C C CC C1CC1 C1=CC1"
          + " C1CO1 C=O C1CCC1";
  static final List<String> PANEL = List.of(TARGETS.split(" "));
  static final Map<String, String> tests = new LinkedHashMap<>();

  static void aliases(String expected, String... forms) {
    for (String query : forms)
      if (tests.put(query, expected) != null) throw new AssertionError(query);
  }

  static {
    aliases(PRIMARY, "C[$([NH2])]", "[$([NH2])]C", "[$(C[NH2])]");
    aliases(PRIMARY + " NNC NN.C", "[$([NH2])]");
    aliases(OH, "[$([OH])]", "C[$([O][H])]", "[$([O][H])]C");
    aliases(OH + " O O.C", "[$([O][H])]", "[#8][H]");
    aliases("N1CC1", "[$([NH]1CC1)]", "[$([NH]%12CC%12)]");
    aliases("NC1CC1 CNC1CC1 CN(C)C1CC1", "[$([CH]1CC1)]N", "N[$([CH]1CC1)]");
    aliases(N_OR_O_H, "[$([O,N][H])]C", "C[$([N,O][H])]", "[H][O,N]C");
    for (String n : List.of("1", "%12")) {
      for (String ring : List.of("C" + n + "CC~" + n, "C~" + n + "CC" + n)) {
        aliases(
            BOTH_RING, "[H][O,N][$(" + ring + ")]", "[$(" + ring + ")][N,O][H]", "[H][O,N]" + ring);
        aliases(N_RING, "[H][N][$(" + ring + ")]", "[$(" + ring + ")][N][H]");
      }
    }
    // The target needs one carbon that is not adjacent to an NH2 group.
    aliases(
        String.join(" ", PANEL.stream().filter(s -> !Set.of("CN", "O", "N").contains(s)).toList()),
        "[C;!$(C[NH2])]");
  }

  static StereoMolecule parse(SmilesParser parser, String text) throws Exception {
    var m = new StereoMolecule();
    parser.parse(m, text);
    return m;
  }

  static boolean hit(StereoMolecule q, StereoMolecule t, boolean indexed) {
    if (indexed) {
      var s = new SSSearcherWithIndex();
      s.setFragment(q, (long[]) null);
      s.setMolecule(t, (long[]) null);
      return s.isFragmentInMolecule();
    }
    var s = new SSSearcher();
    s.setMol(q, t);
    return s.isFragmentInMolecule();
  }

  static void boundaries() throws Exception {
    var auto = new SmilesParser(SMARTS_MODE_GUESS);
    var strict = new SmilesParser(SMARTS_MODE_IS_SMILES);
    for (var p : List.of(auto, strict)) {
      var n = parse(p, "[NH2]");
      if (n.isFragment() || p.isSmarts() || n.getAtomRadical(0) != Molecule.cAtomRadicalStateD)
        throw new AssertionError("ordinary radical");
    }
    try {
      parse(strict, "[$([NH]1CC1)]");
      throw new AssertionError("strict accepted recursion");
    } catch (Exception expected) {
      if (!expected.getMessage().contains("$")) throw expected;
    }
    for (int mode : List.of(SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS)) {
      // Keep the unrepresentable top hydrogen bucket visible outside the ordinary hit matrix.
      for (String text :
          List.of(
              "[$([NH3+])]",
              "C[$([NH3+])]",
              "[$(C)][NH3+]",
              "[$(C)].[NH3+]",
              "[C,N].[NH3+]",
              "[$([NH4+])]",
              "[$([13CH3])]",
              "[$([CH3])]")) {
        var reader = new SmilesParser(mode | MODE_CREATE_SMARTS_WARNING);
        var query = parse(reader, text);
        var hits = new ArrayList<String>();
        for (String target :
            List.of(
                "C[NH3+]",
                "CC[NH3+]",
                "C[NH2+]C",
                "[NH4+]",
                "[NH4+].CC(=O)[O-]",
                "[13CH4]",
                "[13CH3]C",
                "C",
                "CC")) {
          boolean direct = hit(new StereoMolecule(query), parse(strict, target), false);
          if (direct != hit(new StereoMolecule(query), parse(strict, target), true))
            throw new AssertionError("index disagreement " + text + " " + target);
          if (direct) hits.add(target);
        }
        System.err.println(
            "boundary "
                + mode
                + " "
                + text
                + " "
                + hits
                + " warning=["
                + reader.getSmartsWarning()
                + "]");
      }
      var warning = new SmilesParser(mode | MODE_CREATE_SMARTS_WARNING);
      parse(warning, "[Cv15]");
      if (!warning.getSmartsWarning().contains("v15")) throw new AssertionError("warning control");
      var four = parse(new SmilesParser(mode), "[$([#6]([H])([H])([H])[H])]");
      var explicit = parse(new SmilesParser(mode | MODE_MAKE_HYDROGEN_EXPLICIT), "[$([NH2])]");
      System.err.printf(
          "mode %d methane %s ethane %s explicit atoms %d radical %d H-mask %d%n",
          mode,
          hit(four, parse(strict, "C"), false),
          hit(four, parse(strict, "CC"), false),
          explicit.getAllAtoms(),
          explicit.getAtomRadical(0),
          explicit.getAtomQueryFeatures(0) & Molecule.cAtomQFHydrogen);
    }
  }

  public static void main(String[] args) throws Exception {
    if (PANEL.size() != new HashSet<>(PANEL).size()) throw new AssertionError("target duplicate");
    var ordinary = new SmilesParser();
    ordinary.setRandomSeed(356);
    var targets = new LinkedHashMap<String, StereoMolecule>();
    for (var text : PANEL) targets.put(text, parse(ordinary, text));
    System.err.println("targets " + TARGETS);
    boundaries();
    int bad = 0;
    System.out.println("query\tmode\tdetected\tmissed\textra\tindexDisagreement\texpected\terror");
    for (var entry : tests.entrySet()) {
      var expected = Set.of(entry.getValue().split(" "));
      if (!targets.keySet().containsAll(expected)) throw new AssertionError("absent target");
      for (int mode : List.of(SMARTS_MODE_GUESS, SMARTS_MODE_IS_SMARTS)) {
        var parser = new SmilesParser(mode);
        parser.setRandomSeed(356);
        var missed = new TreeSet<String>();
        var extra = new TreeSet<String>();
        var index = new TreeSet<String>();
        String error = "";
        boolean detected = false;
        try {
          var q = parse(parser, entry.getKey());
          detected = parser.isSmarts() && q.isFragment();
          for (var row : targets.entrySet()) {
            boolean direct = hit(new StereoMolecule(q), new StereoMolecule(row.getValue()), false);
            boolean indexed = hit(new StereoMolecule(q), new StereoMolecule(row.getValue()), true);
            if (direct != indexed) index.add(row.getKey());
            if (direct != expected.contains(row.getKey()))
              (direct ? extra : missed).add(row.getKey());
          }
          if (mode == SMARTS_MODE_GUESS && (parse(parser, "CC").isFragment() || parser.isSmarts()))
            throw new AssertionError("reuse");
        } catch (Exception | AssertionError e) {
          error = e.toString();
        }
        if (!detected
            || !missed.isEmpty()
            || !extra.isEmpty()
            || !index.isEmpty()
            || !error.isEmpty()) bad++;
        System.out.printf(
            "%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s%n",
            entry.getKey(),
            mode,
            detected,
            String.join(" ", missed),
            String.join(" ", extra),
            String.join(" ", index),
            entry.getValue(),
            error);
      }
    }
    System.err.printf(
        "forms %d targets %d modes 2 differences %d%n", tests.size(), targets.size(), bad);
    if (bad != 0) throw new AssertionError("review differences");
  }
}
