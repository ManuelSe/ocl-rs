import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.synthon.*;
import com.actelion.research.chem.reaction.*;
import java.io.*;
import java.net.*;
import java.nio.file.*;
import java.util.*;

public class ReviewReactionStreams {
  static StereoMolecule mol(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(174);
    return parser.parseMolecule(s);
  }

  // Called in an isolated class loader with the writer build.
  public static byte[] write(String kind) throws IOException {
    var d = new DatabaseReaction();
    d.setName(kind);
    d.setReactionRegNo(43312);
    d.setReactionYield(-1);
    boolean amine = kind.equals("amine");
    var left =
        mol(amine ? "[CH3:1][CH2:2]Br" : "[13CH3:1][C:2](=[O:3])[CH2:4][C:5](=[O:6])[CH3:7]");
    var right = mol(amine ? "[NH3:3]" : "[OH:8][OH:9]");
    var product =
        mol(
            amine
                ? "[CH3:1][CH2:2][NH:3][CH2:2][CH3:1]"
                : "[13CH3:1][C:2](=[O:3])[O:8][CH2:4][O:9][C:5](=[O:6])[CH3:7]");
    d.addReactant(left);
    if (kind.equals("edited")) {
      d.addProduct(product);
      d.setMoleculeRegNo(0, 601);
      d.setMoleculeRegNo(1, 603);
      d.addReactant(right);
      d.setMoleculeRegNo(1, 602);
    } else {
      d.addReactant(right);
      if (kind.equals("short")) {
        d.setMoleculeRegNo(0, 601);
        d.setMoleculeRegNo(1, 602);
        d.addProduct(product);
      } else {
        d.addProduct(product);
        for (int i = 0; i < 3; i++) d.setMoleculeRegNo(i, 601 + i);
      }
    }
    var bytes = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(bytes)) {
      out.writeObject(d);
    }
    return bytes.toByteArray();
  }

  static DatabaseReaction read(byte[] bytes) throws Exception {
    try (var in = new ObjectInputStream(new ByteArrayInputStream(bytes))) {
      return (DatabaseReaction) in.readObject();
    }
  }

  static String ids(DatabaseReaction d) {
    var values = new ArrayList<Integer>();
    for (int i = 0; i < d.getMolecules(); i++) values.add(d.getMoleculeRegNo(i));
    return values.toString();
  }

  static void check(boolean ok, String why) {
    if (!ok) throw new AssertionError(why);
  }

  static String graph(StereoMolecule mol) {
    var atoms = new TreeMap<Integer, String>();
    var edges = new TreeSet<String>();
    for (int i = 0; i < mol.getAllAtoms(); i++) {
      int map = mol.getAtomMapNo(i);
      check(map > 0, "unmapped atom " + mol.getAtomicNo(i));
      check(
          mol.getAtomCharge(i) == 0
              && atoms.put(map, mol.getAtomLabel(i) + mol.getAtomMass(i)) == null,
          "charge or map");
    }
    for (int i = 0; i < mol.getAllBonds(); i++) {
      int a = mol.getAtomMapNo(mol.getBondAtom(0, i)), b = mol.getAtomMapNo(mol.getBondAtom(1, i));
      check(
          edges.add(
              Math.min(a, b)
                  + (mol.getBondOrder(i) == 1 ? "-" : mol.getBondOrder(i) == 2 ? "=" : "?")
                  + Math.max(a, b)),
          "edge");
    }
    return atoms + " " + edges;
  }

  static void repeated(DatabaseReaction d, boolean amine) throws Exception {
    String expected =
        amine
            ? graph(d.getProduct(0))
            : "{1=C13, 2=C0, 3=O0, 4=C0, 5=C0, 6=O0, 7=C0, 8=O0, 9=O0} [1-2, 2-8, 2=3, 4-8, 4-9,"
                + " 5-7, 5-9, 5=6]";
    check(graph(d.getProduct(0)).equals(expected), "input graph");
    var source = new ArrayList<StereoMolecule>();
    var originals = new ArrayList<String>();
    for (int i = 0; i < d.getMolecules(); i++) {
      var m = d.getMolecule(i);
      source.add(m);
      originals.add(stamp(m));
    }
    String ids = ids(d);
    for (int round = 0; round < 2; round++) {
      var roles = SynthonCreator.create(d);
      check(roles.length == d.getReactants() && roles.length == (amine ? 3 : 2), "role count");
      var parts = new ArrayList<StereoMolecule>();
      for (int i = 0; i < source.size(); i++) {
        check(
            d.getMolecule(i) == source.get(i) && originals.get(i).equals(stamp(source.get(i))),
            "source changed");
        if (i < roles.length) {
          check(roles[i].getReactant(0) == source.get(i), "role source");
          var part = roles[i].getProduct(0);
          check(
              part.getFragments().length == (amine ? 1 : i == 0 ? 3 : 2),
              "role " + i + " pieces " + part.getFragments().length);
          if (!amine) {
            var maps = new TreeSet<Integer>();
            var connectors = new TreeSet<Integer>();
            for (int a = 0; a < part.getAllAtoms(); a++) {
              int n = part.getAtomicNo(a);
              if (n >= 92) check(part.getAtomMapNo(a) == 0 && connectors.add(n), "connector");
              else check(maps.add(part.getAtomMapNo(a)), "repeated map");
            }
            check(maps.equals(i == 0 ? Set.of(1, 2, 3, 4, 5, 6, 7) : Set.of(8, 9)), "owner");
            check(connectors.equals(Set.of(92, 93, 94, 95)), "pairs");
          }
          parts.add(part);
        }
      }
      check(
          ids.equals(ids(d)) && d.getReactionRegNo() == 43312 && d.getReactionYield() == -1,
          "metadata drift");
      if (round != 0) Collections.reverse(parts);
      var result = SynthonReactor.react(parts);
      check(result != null && expected.equals(graph(result)), "assembly");
      if (amine) check(result.getIDCode().equals(mol("CCNCC").getIDCode()), "diethylamine");
    }
  }

  static String stamp(StereoMolecule m) {
    var text = new StringBuilder();
    for (int i = 0; i < m.getAllAtoms(); i++)
      text.append(
          List.of(
              m.getAtomicNo(i),
              m.getAtomMass(i),
              m.getAtomCharge(i),
              m.getAtomMapNo(i),
              m.getAtomX(i),
              m.getAtomY(i),
              m.getAtomZ(i)));
    for (int i = 0; i < m.getAllBonds(); i++)
      text.append(List.of(m.getBondAtom(0, i), m.getBondAtom(1, i), m.getBondType(i)));
    return text.toString();
  }

  static void run(String kind, byte[] bytes) throws Exception {
    var d = read(bytes);
    System.out.println(kind + " initial " + ids(d));
    check(
        d.getReactionRegNo() == 43312 && d.getReactionYield() == -1 && d.getMolecules() == 3,
        "archive fields");
    if (kind.equals("short")) {
      check(ids(d).equals("[601, 602, -1]") || ids(d).equals("[601, 602, 0]"), "short prefix");
      boolean shortTable = false;
      try {
        d.setMoleculeRegNo(2, 603);
        check(ids(d).equals("[601, 602, 603]"), "assignment");
        System.out.println("direct assigned");
      } catch (ArrayIndexOutOfBoundsException ex) {
        shortTable = true;
        System.out.println("direct short table");
      }
      d = read(bytes);
      d.addReactant(mol("O"), 1);
      d.setMoleculeRegNo(3, 603);
      check(ids(d).equals("[601, 0, 602, 603]"), "insert " + ids(d));
      System.out.println("assignment after insertion ok");
      check(!shortTable, "direct assignment to missing slot");
      return;
    }
    if (kind.equals("warm"))
      for (int i = 0; i < d.getMolecules(); i++)
        d.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
    if (kind.equals("amine")) {
      var first = d.getReactant(0);
      var second = d.getReactant(1);
      var product = d.getProduct(0);
      int result = new ReactionClassifier().classify(ReactionClassifier.cIndexOnePermToFile, d);
      check(
          result == 0
              && first == d.getReactant(1)
              && second == d.getReactant(2)
              && product == d.getProduct(0),
          "classification " + result);
      System.out.println("classified " + ids(d));
    }
    repeated(d, kind.equals("amine"));
    System.out.println(kind + " assembly ok");
    check(
        ids(d).equals(kind.equals("amine") ? "[0, 601, 602, 603]" : "[601, 602, 603]"),
        "IDs " + ids(d));
  }

  public static void main(String[] args) throws Exception {
    try (var paths = Files.list(Path.of("."))) {
      check(paths.findAny().isEmpty(), "use empty directory");
    }
    var urls = new ArrayList<URL>();
    urls.add(ReviewReactionStreams.class.getProtectionDomain().getCodeSource().getLocation());
    for (String file : args) urls.add(Path.of(file).toRealPath().toUri().toURL());
    int failures = 0;
    try (var writer =
        new URLClassLoader(urls.toArray(new URL[0]), ClassLoader.getPlatformClassLoader())) {
      var method = writer.loadClass("ReviewReactionStreams").getMethod("write", String.class);
      for (String kind : List.of("clean", "warm", "edited", "short", "amine")) {
        try {
          run(kind, (byte[]) method.invoke(null, kind));
          System.out.println(kind + " PASS");
        } catch (AssertionError | Exception ex) {
          System.out.println(kind + " FAIL " + ex);
          failures++;
        }
      }
    }
    if (failures > 0) throw new AssertionError(failures + " cases failed");
  }
}
