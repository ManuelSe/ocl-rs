import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.DockingEngine.ScoringFunction;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import com.google.gson.Gson;
import java.io.*;
import java.util.*;

public class ZincPose {
  static final List<String> names =
      List.of("C1", "C2", "C3", "C4", "N1", "N2", "N3", "N4", "O1", "O2", "O3", "S1", "S2");
  static final Gson json = new Gson();

  static StereoMolecule reference(PDBFileEntry entry, int charge) {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 6, 6, 6, 7, 7, 7, 7, 8, 8, 8, 16, 16}) m.addAtom(z);
    var seen = new HashSet<Integer>();
    for (var atom : entry.getAtomRecords()) {
      if (!"AZM".equals(atom.getResName()) || atom.getAuthSeqID() != 701) continue;
      int i = names.indexOf(atom.getLabelAtomName());
      if (i < 0 || !seen.add(i) || m.getAtomicNo(i) != atom.getAtomicNo())
        throw new IllegalStateException("AZM");
      m.getAtomCoordinates(i).set(atom.getX(), atom.getY(), atom.getZ());
    }
    if (seen.size() != 13) throw new IllegalStateException("incomplete site");
    for (int[] edge :
        new int[][] {
          {0, 6, 2}, {0, 11, 1}, {0, 12, 1}, {1, 5, 2}, {1, 7, 1}, {1, 12, 1}, {2, 3, 1}, {2, 7, 1},
          {2, 10, 2}, {4, 11, 1}, {5, 6, 1}, {8, 11, 2}, {9, 11, 2}
        }) m.addBond(edge[0], edge[1], edge[2]);
    m.setAtomCharge(4, charge);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static void isolate(PDBFileEntry entry, StereoMolecule rec) {
    Coordinates zinc = null;
    var excluded = new ArrayList<Coordinates>();
    for (var atom : entry.getAtomRecords()) {
      if (atom.getAtomicNo() == 30) {
        if (zinc != null) throw new IllegalStateException("duplicate zinc");
        zinc = new Coordinates(atom.getAtomCoordinates());
      }
      if (List.of("AZM", "ZN", "HOH", "GOL").contains(atom.getResName()))
        excluded.add(new Coordinates(atom.getAtomCoordinates()));
    }
    if (zinc == null) throw new IllegalStateException("missing zinc");
    for (int i = 0; i < rec.getAllAtoms(); i++) {
      for (var point : excluded)
        if (point.distance(rec.getAtomCoordinates(i)) < 1e-5) {
          rec.markAtomForDeletion(i);
          break;
        }
    }
    rec.deleteMarkedAtomsAndBonds();
    int zn = rec.addAtom(30);
    rec.setAtomCharge(zn, 2);
    rec.getAtomCoordinates(zn).set(zinc.x, zinc.y, zinc.z);
  }

  static Object graph(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var atoms = new ArrayList<Object>();
    var bonds = new ArrayList<int[]>();
    for (int i = 0; i < m.getAllAtoms(); i++)
      atoms.add(
          List.of(
              m.getAtomicNo(i),
              m.getAtomCharge(i),
              m.getImplicitHydrogens(i),
              m.getAtomX(i),
              m.getAtomY(i),
              m.getAtomZ(i)));
    for (int i = 0; i < m.getAllBonds(); i++)
      bonds.add(new int[] {m.getBondAtom(0, i), m.getBondAtom(1, i), m.getBondOrder(i)});
    return List.of(atoms, bonds);
  }

  public static void main(String[] args) throws Exception {
    String phase = "input";
    try (var writer = new PrintWriter(args[4])) {
      try {
        File source = new File(args[0]);
        int charge = Integer.parseInt(args[1]);
        var scoring = ScoringFunction.valueOf(args[2]);
        int steps = Integer.parseInt(args[3]);
        var entry =
            args[0].endsWith(".cif")
                ? MMCIFParser.parse(source)
                : new PDBFileParser().parse(source);
        var ref = reference(entry, charge);
        var parser = new SmilesParser();
        parser.setRandomSeed(19);
        var query =
            parser.parseMolecule(
                charge == -1 ? "CC(=O)Nc1nnc(S(=O)(=O)[NH-])s1" : "CC(=O)Nc1nnc(S(=O)(=O)N)s1");
        writer.println(
            json.toJson(List.of("input", charge, scoring.name(), steps, graph(ref), graph(query))));
        phase = "assembly";
        var groups = entry.extractMols(true, false);
        var rec = new StereoMolecule(groups.get("protein").get(0));
        if (args[5].equals("isolated")) isolate(entry, rec);
        rec.ensureHelperArrays(Molecule.cHelperCIP);
        phase = "hydrogens";
        DockingUtils.assignLikelyProtonationStates(rec);
        rec.ensureHelperArrays(Molecule.cHelperCIP);
        String protein = json.toJson(graph(rec));
        writer.println("[\"protein\"," + protein + "]");
        phase = "constructor";
        var engine = new DockingEngine(rec, ref, steps, 4, 8.0, scoring);
        phase = "search";
        var results = engine.dockMolecule(query, 4);
        writer.println(
            json.toJson(
                List.of(
                    "retained",
                    protein.equals(json.toJson(graph(rec))),
                    graph(ref),
                    graph(query))));
        phase = "pose";
        for (var result : results)
          writer.println(
              json.toJson(
                  Arrays.asList(
                      "pose",
                      result.getScore(),
                      result.getContributions() == null
                          ? null
                          : new TreeMap<>(result.getContributions()),
                      graph(result.getPose()))));
        writer.println(json.toJson(List.of("done", results.length)));
      } catch (Exception | AssertionError ex) {
        writer.println(json.toJson(List.of("error", phase, ex.getClass().getSimpleName())));
        ex.printStackTrace();
      }
      if (writer.checkError()) throw new IOException("write failed");
    }
  }
}
