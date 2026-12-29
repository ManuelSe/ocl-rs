import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class ReviewMarkush {
  enum Kind {
    TerminalNO,
    ListOnly,
    AtomOnly,
    AcyclicN,
    Chloride
  }

  static final List<String> targets =
      List.of(
          "CC(=O)O",
          "CC(=O)N",
          "CC(=O)OC",
          "CC(=O)NC",
          "O=C1NCC1",
          "CC(=O)S",
          "CO",
          "CC(=O)Cl",
          "CC(C)=O");

  static Set<Integer> hits(Kind kind) {
    return switch (kind) {
      case TerminalNO -> Set.of(0, 1);
      case ListOnly -> Set.of(0, 1, 2, 3, 4);
      case AtomOnly -> Set.of(1);
      case AcyclicN -> Set.of(1, 3);
      case Chloride -> Set.of(7);
    };
  }

  static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(137);
    return p.parseMolecule(s);
  }

  static StereoMolecule core(boolean fragment) {
    var m = mol("CC=O");
    m.addBond(1, m.addAtom(142), cBondTypeSingle);
    m.setFragment(fragment);
    return m;
  }

  static StereoMolecule group(Kind kind) {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(0), m.addAtom(kind == Kind.Chloride ? 17 : 7), cBondTypeSingle);
    m.setAtomX(1, 1.5);
    if (kind == Kind.TerminalNO || kind == Kind.ListOnly) m.setAtomList(1, new int[] {7, 8});
    if (kind == Kind.TerminalNO || kind == Kind.AtomOnly)
      m.setAtomQueryFeature(1, cAtomQFNoMoreNeighbours, true);
    if (kind == Kind.TerminalNO || kind == Kind.AcyclicN)
      m.setBondQueryFeature(0, cBondQFNotRing, true);
    return m;
  }

  static StereoMolecule transport(StereoMolecule m, String via) {
    return switch (via) {
      case "direct" -> m;
      case "V2000" -> new MolfileParser().getCompactMolecule(new MolfileCreator(m).getMolfile());
      case "V3000" -> new MolfileParser().getCompactMolecule(new MolfileV3Creator(m).getMolfile());
      default -> throw new IllegalArgumentException();
    };
  }

  static boolean search(StereoMolecule q, StereoMolecule target, boolean indexed) {
    if (indexed) {
      var b = new SSSearcherWithIndex();
      b.setFragment(q, (long[]) null);
      b.setMolecule(target, (long[]) null);
      return b.isFragmentInMolecule();
    }
    var s = new SSSearcher();
    s.setFragment(q);
    s.setMolecule(target);
    return s.isFragmentInMolecule();
  }

  static void verify(StereoMolecule m, Kind kind, boolean fragment, Set<String> failures) {
    if (m.getAllAtoms() != 4 || m.getAllBonds() != 3) failures.add("size");
    if (!m.isFragment() && kind != Kind.Chloride) failures.add("notQuery");
    if (!m.isFragment() && fragment) failures.add("lostCoreMode");
    if (kind == Kind.Chloride && !fragment) {
      if (m.isFragment()) failures.add("ClMode");
      if (m.getImplicitHydrogens() != 3) failures.add("ClHydrogens");
      if (!m.getIDCode().equals(mol("CC(=O)Cl").getIDCode())) failures.add("ClID");
    }
    // Setting the flag on a copy lets a caller try searching even after an ordinary product was
    // returned.
    var query = new StereoMolecule(m);
    query.setFragment(true);
    for (boolean stored : List.of(false, true)) {
      var q = stored ? new IDCodeParser().getCompactMolecule(query.getIDCode()) : query;
      for (boolean indexed : List.of(false, true))
        for (int i = 0; i < targets.size(); i++) {
          boolean ok = search(q, mol(targets.get(i)), indexed);
          if (ok != hits(kind).contains(i)) failures.add((ok ? "extra" : "miss") + i);
        }
    }
  }

  static void run(Kind kind, boolean fragment, String via, boolean mixed, Set<String> failures)
      throws Exception {
    var core = core(fragment);
    var group = group(kind);
    if (mixed) group.addMolecule(group(Kind.Chloride));
    var source = transport(group, via);
    int zeros = 0;
    for (int i = 0; i < source.getAllAtoms(); i++) if (source.getAtomicNo(i) == 0) zeros++;
    if (zeros != (mixed ? 2 : 1)) failures.add("inputZeros" + zeros);
    var lib = new MarkushStructure();
    lib.addCore(core);
    lib.addRGroup(source);
    String coreID = core.getIDCode(), sourceID = source.getIDCode();
    lib.validate();
    for (int i = 0; i < (mixed ? 2 : 1); i++) {
      var m = lib.getNextEnumeration();
      verify(m, i == 0 ? kind : Kind.Chloride, fragment, failures);
    }
    if (lib.getNextEnumeration() != null) failures.add("count");
    if (core.isFragment() != fragment
        || !core.getIDCode().equals(coreID)
        || !source.getIDCode().equals(sourceID)) failures.add("inputs");
  }

  static void independentList(String path) throws java.io.IOException {
    var text = java.nio.file.Files.readString(java.nio.file.Path.of(path));
    var q = new MolfileParser().getCompactMolecule(text);
    if (q == null || !Arrays.equals(q.getAtomList(1), new int[] {7, 8}))
      throw new AssertionError("independent list");
    for (String t : List.of("CN", "CO", "CC", "CS"))
      for (boolean indexed : List.of(false, true))
        if (search(q, mol(t), indexed) != Set.of("CN", "CO").contains(t))
          throw new AssertionError(t);
    System.err.println("Independent list search passed, backing atomic number " + q.getAtomicNo(1));
  }

  public static void main(String[] args) throws java.io.IOException {
    if (args.length == 1) independentList(args[0]);
    int n = 0, bad = 0;
    System.out.println("producer\tchoice\tcoreFragment\tchlorideSibling\tdifferences");
    for (String via : List.of("direct", "V2000", "V3000"))
      for (Kind k : Kind.values())
        for (boolean f : List.of(false, true))
          for (boolean mixed : List.of(false, true)) {
            if (mixed && k != Kind.TerminalNO) continue;
            n++;
            var failures = new TreeSet<String>();
            try {
              run(k, f, via, mixed, failures);
            } catch (Exception | AssertionError e) {
              failures.add(e.toString());
            }
            System.out.println(
                via + "\t" + k + "\t" + f + "\t" + mixed + "\t" + String.join(",", failures));
            if (!failures.isEmpty()) bad++;
          }
    if (bad > 0) throw new AssertionError(bad + "/" + n + " definitions");
  }
}
