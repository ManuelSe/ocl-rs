import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.DatabaseReaction;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionClassifier;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.Map;
import java.util.TreeMap;

import static com.actelion.research.chem.reaction.ReactionClassifier.*;

/** Sequential public API checks. The original classifier writes errout.txt in the process cwd. */
public final class ClassifierSequences {
  private static final Map<String, Integer> failures = new TreeMap<>();
  private static int checks, calls;

  private static void check(String key, boolean holds) {
    checks++;
    if (!holds) failures.merge(key, 1, Integer::sum);
  }

  private static StereoMolecule molecule(String smiles) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(19);
    return parser.parseMolecule(smiles);
  }

  private static Reaction pair(String left, String right) {
    Reaction r = new Reaction();
    r.addReactant(molecule(left));
    r.addProduct(molecule(right));
    return r;
  }

  private static ReactionClassifier seeded() {
    ReactionClassifier c = new ReactionClassifier();
    calls++;
    if (c.classify(pair("[CH3:1][OH:2]", "[CH2:1]=[O:2]")) != 0 || c.getClassificationResult() == null)
      throw new AssertionError("missing successful control");
    return c;
  }

  private static void attempt(String key, ReactionClassifier c, Reaction r, int mode, int expected) {
    calls++;
    try {
      int code = c.classify(mode, r);
      check(key + ".code", code == expected);
      check("result." + code, (c.getClassificationResult() == null) == (code != 0));
    } catch (ArrayIndexOutOfBoundsException | NullPointerException e) {
      check(key + "." + e.getClass().getSimpleName(), false);
    }
  }

  private static void substitution(int label, boolean auto, int helpers) {
    Reaction r = new Reaction();
    r.setFragment(true);
    r.addReactant(molecule("CBr"));
    r.addProduct(molecule("CO"));
    check("emptyCache", r.getHighestMapNo() == 0);
    for (int i = 0; i < 2; i++) {
      StereoMolecule m = r.getMolecule(i);
      m.setAtomMapNo(0, label, auto);
      if (helpers != 0) m.ensureHelperArrays(helpers);
    }
    check("fragment", !r.isFragment());
    check("maximum", r.getHighestMapNo() == label);
    ReactionClassifier c = seeded();
    attempt("label", c, r, cIndexNone, label > 32767 ? 29 : 0);
    if (label <= 32767) {
      var result = c.getClassificationResult();
      check("substitution", result != null && result.mUnitRxns == 1 && "S".equals(result.mUnitName[0]));
    }
    for (int i = 0; i < 2; i++) {
      StereoMolecule m = r.getMolecule(i);
      check("identity", m.getAtomMapNo(0) == label && m.isAutoMappedAtom(0) == auto);
    }
  }

  // One mapped alkyl bromide used twice. The product has two copies of each alkyl label.
  private static void duplicate(int label, boolean ethyl, int mode) {
    DatabaseReaction r = new DatabaseReaction();
    StereoMolecule alkyl = molecule(ethyl ? "[CH3:4]CBr" : "CBr");
    StereoMolecule amine = molecule(ethyl ? "[CH3:4]C[NH:2]C[CH3:4]" : "C[NH:2]C");
    int at = ethyl ? 1 : 0;
    alkyl.setAtomMapNo(at, label, false);
    amine.setAtomMapNo(at, label, false);
    amine.setAtomMapNo(at + 2, label, false);
    r.setReactionRegNo(2301);
    r.setReactionYield(83);
    r.addReactant(alkyl);
    r.addReactant(molecule("[NH3:2]"));
    r.addProduct(amine);
    for (int i = 0; i < 3; i++) r.setMoleculeRegNo(i, i + 701);
    check("initialMaximum", r.getHighestMapNo() == label);
    int needed = ethyl ? 2 : 1;
    int expected = label > 32767 ? 29 : label + needed > 32767 ? cErrorProdRemapFailed : 0;
    ReactionClassifier c = seeded();
    String previous = null;
    for (int trial = 0; trial < 2; trial++) {
      attempt("duplicate", c, r, mode, expected);
      check("record", r.getReactionRegNo() == 2301 && r.getReactionYield() == 83);
      int shift = expected == 0 ? 1 : 0;
      check("count." + expected, r.getReactants() == 2 + shift && r.getProducts() == 1);
      check("order", r.getReactant(shift) == alkyl && r.getProduct(0) == amine);
      check("finalMaximum", r.getHighestMapNo() == label + shift * needed);
      for (int i = 0; i < 3; i++)
        check("registry", r.getMoleculeRegNo(i + shift) == i + 701);
      if (expected == 0) {
        check("copy", r.getMoleculeRegNo(0) == 0 && r.getReactant(0) != alkyl);
        check("pairing", r.isMapped());
        var result = c.getClassificationResult();
        if (result != null) {
          String snapshot = Arrays.deepToString(new Object[]{result.mUnitRxns, result.mUnitName,
              result.mIndex, result.mMainClass, result.mStereoInfo, result.mFlashMol, result.mFlashAtom});
          if (trial == 1) check("retry", snapshot.equals(previous));
          previous = snapshot;
        }
      } else {
        check("unmodified", alkyl.getAtomMapNo(at) == label && amine.getAtomMapNo(at) == label
            && amine.getAtomMapNo(at + 2) == label);
      }
    }
  }

  private static void freshPair(int helpers) {
    Reaction r = new Reaction();
    for (int side = 0; side < 2; side++) {
      StereoMolecule m = new StereoMolecule();
      m.setAtomMapNo(m.addAtom(6), 1, false);
      if (helpers != 0) m.ensureHelperArrays(helpers);
      if (side == 0) r.addReactant(m);
      else r.addProduct(m);
    }
    check("freshPair", r.isMapped());
    r.getProduct(0).setAtomMapNo(0, 0, false);
    check("unpaired", !r.isMapped());
  }

  public static void main(String[] args) throws Exception {
    if (args.length < 1 || args.length > 2 || !Files.isSameFile(Path.of("."), Path.of(args[0]))
        || (args.length == 2 && !"observe".equals(args[1])))
      throw new IllegalArgumentException("Run in a new temporary directory and pass its path");
    Path log = Path.of("errout.txt");
    Files.writeString(log, "keep", StandardOpenOption.CREATE_NEW);
    attempt("index", seeded(), pair("C", "C"), cIndexFullPermutation, cErrorNoDatabaseReaction);
    attempt("triple", seeded(), pair("[CH3:1][CH2:1][CH3:1]", "C"), cIndexNone, cErrorEductMapNoOverused);
    for (int helpers : new int[]{0, Molecule.cHelperNeighbours, Molecule.cHelperCIP}) {
      freshPair(helpers);
      for (int label : new int[]{1, 511, 512, 999, 32766, 32767, 32768, Integer.MAX_VALUE})
        for (boolean auto : new boolean[]{false, true}) substitution(label, auto, helpers);
    }
    for (int n : new int[]{1, 63, 64, 65, 66}) {
      String chain = "C".repeat(n);
      for (Reaction r : new Reaction[]{pair(chain, "C"), pair("C", chain)})
        attempt("fragmentLimit", seeded(), r, cIndexNone, n > 64 ? cErrorFragmentAtomLimit : cErrorNoChangingAtoms);
    }
    for (int mode : new int[]{cIndexNone, cIndexOnePermToFile, cIndexFullPermutation})
      for (int label : new int[]{5, 510, 511, 512, 32765, 32766, 32767, 32768})
        for (boolean ethyl : new boolean[]{false, true}) duplicate(label, ethyl, mode);
    check("output", Files.readString(log).equals("keep"));
    Files.delete(log);
    Files.createDirectory(log);
    attempt("directory", new ReactionClassifier(), pair("[CH3:1]Br", "[CH3:1]O"), cIndexNone, 0);
    System.out.println("calls=" + calls + " checks=" + checks + " failures=" + failures);
    if (args.length == 1 && !failures.isEmpty()) throw new AssertionError(failures);
  }
}
