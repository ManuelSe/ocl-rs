import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.DockingEngine.ScoringFunction;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import com.google.gson.Gson;
import java.io.*;
import java.util.*;

public class Redock {
  static final List<String> names = List.of("C1", "C2", "C3", "C4", "C5", "C6", "C", "N1", "N2");
  static final Gson json = new Gson();

  static StereoMolecule reference(PDBFileEntry entry, int charge) {
    var m = new StereoMolecule();
    for (int i = 0; i < 9; i++) m.addAtom(i < 7 ? 6 : 7);
    var seen = new HashSet<Integer>();
    for (var atom : entry.getAtomRecords()) {
      if (!"BEN".equals(atom.getResName())) continue;
      int id = names.indexOf(atom.getLabelAtomName());
      if (id < 0 || !seen.add(id) || m.getAtomicNo(id) != atom.getAtomicNo())
        throw new IllegalStateException("BEN");
      m.getAtomCoordinates(id).set(atom.getX(), atom.getY(), atom.getZ());
    }
    if (seen.size() != 9) throw new IllegalStateException("missing BEN atom");
    for (int i = 0; i < 6; i++) m.addBond(i, (i + 1) % 6, 1 + i % 2);
    m.addBond(0, 6, 1);
    m.addBond(6, 7, 2);
    m.addBond(6, 8, 1);
    m.setAtomCharge(7, charge);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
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
        var query = parser.parseMolecule(charge == 1 ? "NC(=[NH2+])c1ccccc1" : "NC(=N)c1ccccc1");
        writer.println(
            json.toJson(List.of("input", charge, scoring.name(), steps, graph(ref), graph(query))));
        phase = "assembly";
        var groups =
            args[5].equals("detached") ? entry.extractMols(true, false) : entry.extractMols();
        var rec = groups.get("protein").get(0);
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
