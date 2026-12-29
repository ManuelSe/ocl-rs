import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.synthon.*;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.reaction.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

public class ReviewReaction {
  static int failed;

  interface Case {
    void run() throws Exception;
  }

  static void test(String name, Case trial) {
    try {
      trial.run();
      System.out.println(name + " PASS");
    } catch (Exception | AssertionError e) {
      System.out.println(name + " FAIL " + e);
      failed++;
    }
  }

  static void check(boolean value, String why) {
    if (!value) throw new AssertionError(why);
  }

  static StereoMolecule mol(String s) throws Exception {
    var p = new SmilesParser();
    p.setRandomSeed(811);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static DatabaseReaction example(String b, String product) throws Exception {
    var d = new DatabaseReaction();
    d.addReactant(mol("[CH3:1]Br"));
    d.addReactant(mol(b));
    d.addProduct(mol(product));
    d.setReactionYield(75);
    d.setReactionRegNo(9811);
    for (int i = 0; i < 3; i++) d.setMoleculeRegNo(i, 701 + i);
    return d;
  }

  static void ids(DatabaseReaction d, int... expected) {
    var actual = new int[d.getMolecules()];
    for (int i = 0; i < actual.length; i++) actual[i] = d.getMoleculeRegNo(i);
    check(Arrays.equals(expected, actual), Arrays.toString(actual));
    check(d.getReactionYield() == 75 && d.getReactionRegNo() == 9811, "record fields");
  }

  static void classify(String b, String product, boolean duplicate) throws Exception {
    var d = example(b, product);
    var a = d.getReactant(0);
    var nucleophile = d.getReactant(1);
    var out = d.getProduct(0);
    var result = new ReactionClassifier().classify(ReactionClassifier.cIndexOnePermToFile, d);
    check(result == 0, "classification " + result);
    int start = duplicate ? 1 : 0;
    check(
        d.getReactants() == 2 + start
            && d.getReactant(start) == a
            && d.getReactant(start + 1) == nucleophile
            && d.getProduct(0) == out,
        "objects");
    if (duplicate) {
      check(
          d.getReactant(0) != a && d.getReactant(0).getAtomMapNo(0) != a.getAtomMapNo(0),
          "separate copy");
      ids(d, 0, 701, 702, 703);
    } else ids(d, 701, 702, 703);
  }

  static void reuse() throws Exception {
    var d = example("[NH3:2]", "[CH3:1][NH2:2]");
    var other = new Reaction();
    other.addReactant(mol("CCO"));
    other.addProduct(mol("CC=O"));
    var f = ReactionEncoder.encode(other, true, false);
    check(
        ReactionEncoder.decode(f[0], f[1], f[2], null, null, true, d) == d
            && d.getMolecules() == 2
            && d.getProduct(0).getIDCode().equals(mol("CC=O").getIDCode()),
        "target");
    ids(d, -1, -1);
    d.setMoleculeRegNo(1, 906);
    ids(d, 0, 906);
  }

  static void stream() throws Exception {
    var bytes = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(bytes)) {
      out.writeObject(example("[NH3:2]", "[CH3:1][NH2:2]"));
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
      var d = (DatabaseReaction) in.readObject();
      Reaction base = d;
      base.addCatalyst(mol("[Pd]"));
      ids(d, 701, 702, 703);
      base.removeCatalysts();
      try {
        base.addProduct(mol("C"), 2);
        throw new AssertionError("accepted invalid position");
      } catch (IndexOutOfBoundsException expected) {
      }
      ids(d, 701, 702, 703);
      base.addProduct(mol("[Br-]"), 0);
      base.addReactant(mol("O"));
      ids(d, 701, 702, 0, 0, 703);
      d.setMoleculeRegNo(3, 999);
      ids(d, 701, 702, 0, 999, 703);
    }
  }

  static StereoMolecule transform(Reaction reaction, String block) throws Exception {
    var reactor =
        new Reactor(
            reaction,
            Reactor.MODE_RETAIN_COORDINATES
                | Reactor.MODE_FULLY_MAP_REACTIONS
                | Reactor.MODE_REMOVE_DUPLICATE_PRODUCTS
                | Reactor.MODE_ALLOW_CHARGE_CORRECTIONS,
            Integer.MAX_VALUE);
    check(reactor.setReactant(0, mol(block)), "reactant");
    var codes = reactor.getProductIDCodes();
    var hashes = new HashSet<Long>();
    for (var row : reactor.getProducts())
      for (var m : row) hashes.add(CanonizerUtil.getTautomerHash(m, true));
    check(
        hashes.size() == 1 && codes.length == 1 && codes[0].length == 1,
        "ambiguous " + codes.length);
    return new IDCodeParser().getCompactMolecule(codes[0][0]);
  }

  static int next(StereoMolecule m, int source, int element, int order, int previous) {
    int found = -1;
    for (int i = 0; i < m.getConnAtoms(source); i++) {
      int x = m.getConnAtom(source, i);
      if (x != previous && m.getAtomicNo(x) == element && m.getConnBondOrder(source, i) == order) {
        check(found == -1, "ambiguous neighbour");
        found = x;
      }
    }
    check(found >= 0, "missing neighbour " + element);
    return found;
  }

  static void ester(StereoMolecule m, String stereo) {
    var x = new StereoMolecule(m);
    x.invalidateHelperArrays(Molecule.cHelperAll);
    x.ensureHelperArrays(Molecule.cHelperCIP);
    int size = stereo.isEmpty() ? 6 : 8;
    check(x.getAllAtoms() == size && x.getAllBonds() == size - 1, "ester size");
    int start = -1;
    for (int i = 0; i < size; i++) {
      check(x.getAtomCharge(i) == 0, "charge");
      if (x.getAtomMass(i) != 0) {
        check(start < 0 && x.getAtomicNo(i) == 6 && x.getAtomMass(i) == 13, "label");
        start = i;
      }
    }
    check(start >= 0, "labelled methyl");
    int carbonyl = next(x, start, 6, 1, -1);
    var path = new HashSet<>(Set.of(start, carbonyl, next(x, carbonyl, 8, 2, -1)));
    int bridge = next(x, carbonyl, 8, 1, -1);
    int methylene = next(x, bridge, 6, 1, carbonyl);
    int end = next(x, methylene, 6, 1, bridge);
    path.addAll(List.of(bridge, methylene, end));
    if (!stereo.isEmpty()) {
      path.add(next(x, end, 9, 1, -1));
      path.add(next(x, end, 17, 1, -1));
      int expected = stereo.equals("@") ? Molecule.cAtomCIPParityRorM : Molecule.cAtomCIPParitySorP;
      check(x.getAtomCIPParity(end) == expected, "CIP " + x.getAtomCIPParity(end));
    }
    check(path.size() == size, "extra component");
  }

  static void substitution() throws Exception {
    var r = example("[NH3:2]", "[CH3:1][NH2:2]");
    r.setName("control");
    r.setFragment(true);
    for (int i = 0; i < 3; i++) r.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
    var roles = SynthonCreator.create(r);
    var result =
        SynthonReactor.react(List.of(transform(roles[0], "CCBr"), transform(roles[1], "N")));
    check(result != null && result.getIDCode().equals(mol("CCN").getIDCode()), "ethylamine");
  }

  static void split(String name, String stereo, boolean exchange) throws Exception {
    var r = new Reaction();
    r.setName(name);
    boolean chiral = !stereo.isEmpty();
    String tail = chiral ? "[C" + stereo + "H:5]([F:7])[Cl:8]" : "[CH3:5]";
    String acyl = "[13CH3:1][C:2](=[O:3])";
    var ketone = mol(acyl + "[CH2:4]" + tail);
    var oxygen = mol("[OH2:6]");
    r.addReactant(exchange ? oxygen : ketone);
    r.addReactant(exchange ? ketone : oxygen);
    r.addProduct(mol(acyl + "[O:6][CH2:4]" + tail));
    r.setFragment(true);
    for (int i = 0; i < 3; i++) r.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
    var roles = SynthonCreator.create(r);
    int k = exchange ? 1 : 0;
    String side = chiral ? "[C" + stereo + "H](F)Cl" : "C";
    var a = transform(roles[k], "[13CH3]C(=O)C" + side);
    var b = transform(roles[1 - k], "O");
    var result = SynthonReactor.react(exchange ? List.of(b, a) : List.of(a, b));
    String expected = "[13CH3]C(=O)OC" + side;
    check(
        result != null && result.getIDCode().equals(mol(expected).getIDCode()),
        "result " + (result == null ? "none" : IsomericSmilesCreator.createSmiles(result)));
    ester(result, stereo);
    for (int i = 0; i < 2; i++) {
      var disk = new RXNFileParser().getReaction(new File(name + "_" + i + ".rxn"), true);
      for (var s : List.of(roles[i].getProduct(0), disk.getProduct(0))) {
        var maps = new TreeSet<Integer>();
        var connectors = new TreeSet<Integer>();
        for (int x = 0; x < s.getAllAtoms(); x++)
          if (s.getAtomicNo(x) >= 92) connectors.add(s.getAtomicNo(x));
          else maps.add(s.getAtomMapNo(x));
        var required =
            i != k ? Set.of(6) : chiral ? Set.of(1, 2, 3, 4, 5, 7, 8) : Set.of(1, 2, 3, 4, 5);
        check(
            maps.equals(required)
                && connectors.equals(Set.of(92, 93))
                && s.getAllAtoms() == required.size() + 2,
            "role " + maps + connectors);
      }
    }
  }

  public static void main(String[] args) throws Exception {
    try (var paths = Files.list(Path.of("."))) {
      check(paths.findAny().isEmpty(), "run in empty directory");
    }
    test("single", () -> classify("[NH3:2]", "[CH3:1][NH2:2]", false));
    test("amine", () -> classify("[NH3:2]", "[CH3:1][NH:2][CH3:1]", true));
    test("ether", () -> classify("[OH2:2]", "[CH3:1][O:2][CH3:1]", true));
    test("stream", ReviewReaction::stream);
    test("reuse", ReviewReaction::reuse);
    test("substitution", ReviewReaction::substitution);
    for (String s : List.of("", "@", "@@"))
      for (boolean swap : List.of(false, true)) {
        var name = "insert" + s.length() + (swap ? "B" : "A");
        test(name, () -> split(name, s, swap));
      }
    if (failed != 0) throw new AssertionError(failed + " failures");
  }
}
