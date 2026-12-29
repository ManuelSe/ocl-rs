import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.Mutation.MUTATION_SWAP_SUBSTITUENT;

import com.actelion.research.chem.*;
import java.util.*;

class SwapSequences {
  // The ring traversal and branch slots stay fixed. Moving a whole branch leaves
  // the incoming ring atom first in that branch's local SMILES neighbour order.
  record Pair(String ring, String left, String right) {
    String smiles(boolean exchange) {
      return ring.formatted(exchange ? right : left, exchange ? left : right);
    }
  }

  private static final String PYRIDINE = "n1c(%s)cc(%s)cc1";
  private static final String ETHER = "O1[C@H](%s)CC[C@H](%s)C1";
  private static final Pair[] PAIRS = {
    new Pair(PYRIDINE, "[13C@H](F)Cl", "[15NH2]"),
    new Pair(PYRIDINE, "[13C@@H](F)Cl", "[15NH2]"),
    new Pair(PYRIDINE, "/C(F)=C(/Br)Cl", "[15NH2]"),
    new Pair(PYRIDINE, "/C(F)=C(\\Br)Cl", "[15NH2]"),
    new Pair(PYRIDINE, "[13C@H](F)Cl", "[C@@H](Br)I"),
    new Pair(ETHER, "[13C@H](F)Cl", "[15NH2]"),
    new Pair(ETHER, "[2H]", "[13CH3]")
  };

  static StereoMolecule parse(String text, int seed) {
    var parser = new SmilesParser();
    parser.setRandomSeed(85);
    var m = parser.parseMolecule(text);
    var rng = new Random(seed);
    for (int a = 0; a < m.getAllAtoms(); a++) m.setAtomMapNo(a, a + 1, false);
    if (seed != 0) {
      for (int a = 1; a < m.getAllAtoms(); a++) m.swapAtoms(a, rng.nextInt(a + 1));
      for (int b = 1; b < m.getAllBonds(); b++) m.swapBonds(b, rng.nextInt(b + 1));
    }
    m.invalidateHelperArrays(cHelperAll);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static String identity(StereoMolecule m) {
    var copy = new StereoMolecule(m);
    copy.invalidateHelperArrays(cHelperAll);
    copy.ensureHelperArrays(cHelperCIP);
    return new Canonizer(copy).getIDCode();
  }

  static void require(boolean value) {
    if (!value) throw new AssertionError();
  }

  static int map(StereoMolecule m, int a) {
    return m.getAtomMapNo(a);
  }

  static Map<Integer, String> atoms(StereoMolecule m) {
    var result = new TreeMap<Integer, String>();
    for (int a = 0; a < m.getAllAtoms(); a++)
      require(
          result.put(
                  map(m, a), m.getAtomicNo(a) + "/" + m.getAtomMass(a) + "/" + m.getAtomCharge(a))
              == null);
    return result;
  }

  static String edge(int a, int b) {
    return Math.min(a, b) + "-" + Math.max(a, b);
  }

  static Map<String, Integer> bonds(StereoMolecule m) {
    m.ensureHelperArrays(cHelperRings);
    var result = new TreeMap<String, Integer>();
    for (int b = 0; b < m.getAllBonds(); b++) {
      var key = edge(map(m, m.getBondAtom(0, b)), map(m, m.getBondAtom(1, b)));
      require(result.put(key, m.isAromaticBond(b) ? 0 : m.getBondOrder(b)) == null);
    }
    return result;
  }

  static Map<String, Integer> swapped(StereoMolecule m, Mutation swap) {
    var expected = bonds(m);
    int x = map(m, swap.mWhere1),
        y = map(m, swap.mWhere2),
        l = map(m, swap.mSpecifier1),
        r = map(m, swap.mSpecifier2);
    require(expected.remove(edge(x, l)) == 1 && expected.remove(edge(y, r)) == 1);
    require(expected.put(edge(x, r), 1) == null && expected.put(edge(y, l), 1) == null);
    return expected;
  }

  static boolean valid(StereoMolecule m) {
    try {
      m.validate();
      return true;
    } catch (Exception invalid) {
      return false;
    }
  }

  static void check(
      String key,
      String stage,
      StereoMolecule source,
      StereoMolecule product,
      Map<String, Integer> expected,
      String id) {
    boolean before = valid(product);
    boolean labels = atoms(source).equals(atoms(product));
    boolean graph = expected.equals(bonds(product));
    boolean stereo = id.equals(identity(product));
    product.invalidateHelperArrays(cHelperBitsStereo);
    boolean after = valid(product);
    System.out.println(
        key + " " + stage + " " + labels + " " + graph + " " + stereo + " " + before + " " + after);
  }

  static void paired(int index, int seed) {
    var pair = PAIRS[index];
    var original = identity(parse(pair.smiles(false), 0));
    var expected = identity(parse(pair.smiles(true), 0));
    require(!expected.equals(original));
    String key = index + "-" + seed;
    var source = parse(pair.smiles(false), seed);
    require(valid(source) && identity(source).equals(original));
    var u = new Mutator((String) null);
    var seen = new ArrayList<StereoMolecule>();
    u.setBiasProvider(
        new MutationBiasProvider() {
          public void setBiasReference(StereoMolecule ref) {
            require(ref == source);
          }

          public double getBiasFactor(StereoMolecule m) {
            seen.add(new StereoMolecule(m));
            return 1;
          }
        });
    var choices = u.generateMutationList(source, MUTATION_SWAP_SUBSTITUENT, false);
    u.setBiasProvider(null);
    require(seen.size() == 2 && choices.size() == 2);
    var moved = swapped(source, choices.getFirst());
    for (var score : seen) {
      check(key, "score", source, score, moved, expected);
      if (index == 5 && !identity(score).equals(expected)) {
        String epimer = "O1[C@@H]([15NH2])CC[C@H]([13C@H](F)Cl)C1";
        require(identity(score).equals(identity(parse(epimer, 0))));
      }
    }
    for (var swap : choices) {
      require(moved.equals(swapped(source, swap)));
      var product = new StereoMolecule(source);
      u.performMutation(product, swap);
      check(key, "first", source, product, moved, expected);
      var reverse = u.generateMutationList(product, MUTATION_SWAP_SUBSTITUENT, false);
      require(reverse.size() == 2);
      u.performMutation(product, reverse.getFirst());
      check(key, "second", source, product, bonds(source), original);
    }
    var chain = new StereoMolecule(source);
    for (int step = 0; step < 3; step++)
      require(u.mutate(chain, MUTATION_SWAP_SUBSTITUENT, false).size() == 1);
    check(key, "third", source, chain, moved, expected);
    var products = u.getMutatedSet(source, MUTATION_SWAP_SUBSTITUENT, false, 3);
    require(products.length == 2);
    for (var m : products) check(key, "set", source, m, moved, expected);
    require(identity(source).equals(original));
  }

  static void loss(String text, int seed, String stage) {
    var m = parse(text, seed);
    require(valid(m));
    var u = new Mutator((String) null);
    int count = 0;
    for (var swap : u.generateMutationList(m, MUTATION_SWAP_SUBSTITUENT, false)) {
      int a = swap.mSpecifier1, b = swap.mSpecifier2;
      if (m.getAtomicNo(a) == m.getAtomicNo(b)) continue;
      int left = map(m, swap.mWhere1) == 2 ? a : b;
      String expected = m.getAtomicNo(left) == 6 ? "FC1(F)CC(C)(C)CO1" : "CC1(C)CC(F)(F)CO1";
      var product = new StereoMolecule(m);
      u.performMutation(product, swap);
      check("loss-" + seed, stage, m, product, swapped(m, swap), identity(parse(expected, 0)));
      count++;
    }
    require(count == 4);
  }

  static StereoMolecule relative(String text, int seed, int type) {
    var m = parse(text, seed);
    int centers = 0;
    for (int a = 0; a < m.getAtoms(); a++) {
      if (m.isRingAtom(a) && m.getAtomParity(a) != cAtomParityNone) {
        m.setAtomESR(a, type, 0);
        centers++;
      }
    }
    require(centers == 2);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static void enhanced(int seed, int type) {
    var pair = PAIRS[5];
    var source = relative(pair.smiles(false), seed, type);
    var expected = identity(relative(pair.smiles(true), 0, type));
    require(valid(source) && !expected.equals(identity(source)));
    var u = new Mutator((String) null);
    var choices = u.generateMutationList(source, MUTATION_SWAP_SUBSTITUENT, false);
    require(choices.size() == 2);
    for (var swap : choices) {
      var p = new StereoMolecule(source);
      u.performMutation(p, swap);
      check(
          "group-" + seed,
          type == cESRTypeAnd ? "and" : "or",
          source,
          p,
          swapped(source, swap),
          expected);
      int members = 0;
      for (int a = 0; a < p.getAtoms(); a++) {
        if (p.getAtomESRType(a) == type) {
          require(p.getAtomESRGroup(a) == 0 && (map(p, a) == 2 || map(p, a) == 8));
          members++;
        }
      }
      require(members == 2);
    }
  }

  public static void main(String[] args) {
    for (int i : new int[] {0, 2})
      for (boolean swapped : new boolean[] {false, true})
        require(
            !identity(parse(PAIRS[i].smiles(swapped), 0))
                .equals(identity(parse(PAIRS[i + 1].smiles(swapped), 0))));
    var u = new Mutator((String) null);
    var labelled = parse(PAIRS[0].smiles(false), 0);
    var unlabelled = parse(PAIRS[0].smiles(false).replace("13C", "C"), 0);
    require(!atoms(labelled).equals(atoms(unlabelled)));
    require(!identity(labelled).equals(identity(unlabelled)));
    var single = parse("Clc1ccccc1", 0);
    require(u.getMutatedSet(single, MUTATION_SWAP_SUBSTITUENT, false, 1).length == 0);
    var protectedSite = parse(PAIRS[0].smiles(false), 0);
    protectedSite.setAtomSelection(2, true);
    require(u.generateMutationList(protectedSite, MUTATION_SWAP_SUBSTITUENT, false).isEmpty());
    for (int seed = 0; seed < 12; seed++) {
      for (int i = 0; i < PAIRS.length; i++) paired(i, seed);
      enhanced(seed, cESRTypeAnd);
      enhanced(seed, cESRTypeOr);
      loss("CC1(F)CC(C)(F)CO1", seed, "unknown");
      loss("C[C@]1(F)C[C@@](C)(F)CO1", seed, "assigned");
    }
  }
}
