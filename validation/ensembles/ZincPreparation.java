import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;

public class ZincPreparation {
  static int locate(PDBFileEntry entry, StereoMolecule m, int residue, String name) {
    for (var r : entry.getAtomRecords()) {
      if (!r.getResName().equals("HIS")
          || r.getAuthSeqID() != residue
          || !name.equals(r.getLabelAtomName())) continue;
      for (int i = 0; i < m.getAtoms(); i++)
        if (m.getAtomCoordinates(i).distance(r.getAtomCoordinates()) < 1e-6) return i;
    }
    throw new IllegalStateException(name + " " + residue);
  }

  static List<Object> inspect(PDBFileEntry entry, StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var result = new ArrayList<Object>();
    var acceptors = new HashSet<Integer>();
    ChemPLP.identifyHBondFunctionality(
        m,
        acceptors,
        new HashSet<>(),
        new HashSet<>(),
        new HashSet<>(),
        new HashMap<>(),
        new HashMap<>());
    for (int residue : new int[] {94, 96, 119})
      for (String atom : new String[] {"ND1", "NE2"}) {
        int i = locate(entry, m, residue, atom);
        result.add(
            List.of(
                residue,
                atom,
                m.getAtomCharge(i),
                m.getAllHydrogens(i),
                m.isAromaticAtom(i),
                m.getMetalBondedConnAtoms(i),
                acceptors.contains(i)));
      }
    return result;
  }

  static void neutral(PDBFileEntry entry, StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperCIP);
    for (int residue : new int[] {94, 96, 119}) {
      int c = locate(entry, m, residue, "CE1");
      for (String atom : new String[] {"ND1", "NE2"}) {
        int i = locate(entry, m, residue, atom);
        boolean donor = (residue == 119) == atom.equals("ND1");
        for (int j = 0; j < m.getAllConnAtoms(i); j++) {
          int other = m.getConnAtom(i, j);
          if (m.getAtomicNo(other) == 1) m.markAtomForDeletion(other);
        }
        m.setAtomCharge(i, 0);
        m.setBondType(m.getBond(c, i), donor ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
      }
    }
    m.deleteMarkedAtomsAndBonds();
    m.ensureHelperArrays(Molecule.cHelperCIP);
    DockingUtils.addImplicitHydrogens(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
  }

  public static void main(String[] args) throws Exception {
    String phase = "input";
    try (var writer = new PrintWriter(args[4])) {
      try {
        File source = new File(args[0]);
        int charge = Integer.parseInt(args[1]);
        var scoring = DockingEngine.ScoringFunction.valueOf(args[2]);
        int steps = Integer.parseInt(args[3]);
        var entry =
            args[0].endsWith(".cif")
                ? MMCIFParser.parse(source)
                : new PDBFileParser().parse(source);
        var ref = ZincPose.reference(entry, charge);
        var parser = new SmilesParser();
        parser.setRandomSeed(19);
        var query =
            parser.parseMolecule(
                charge == -1 ? "CC(=O)Nc1nnc(S(=O)(=O)[NH-])s1" : "CC(=O)Nc1nnc(S(=O)(=O)N)s1");
        writer.println(
            ZincPose.json.toJson(
                List.of(
                    "input",
                    charge,
                    scoring.name(),
                    steps,
                    ZincPose.graph(ref),
                    ZincPose.graph(query))));
        phase = "assembly";
        var groups = entry.extractMols(true, false);
        var rec = new StereoMolecule(groups.get("protein").get(0));
        if (!args[5].equals("detached")) ZincPose.isolate(entry, rec);
        rec.ensureHelperArrays(Molecule.cHelperCIP);
        phase = "hydrogens";
        var initial = inspect(entry, rec);
        DockingUtils.assignLikelyProtonationStates(rec);
        var standard = inspect(entry, rec);
        if (args[5].equals("neutral")) neutral(entry, rec);
        writer.println(
            ZincPose.json.toJson(List.of("nitrogen", initial, standard, inspect(entry, rec))));
        rec.ensureHelperArrays(Molecule.cHelperCIP);
        String protein = ZincPose.json.toJson(ZincPose.graph(rec));
        writer.println("[\"protein\"," + protein + "]");
        phase = "constructor";
        var engine = new DockingEngine(rec, ref, steps, 4, 8.0, scoring);
        phase = "search";
        var results = engine.dockMolecule(query, 4);
        writer.println(
            ZincPose.json.toJson(
                List.of(
                    "retained",
                    protein.equals(ZincPose.json.toJson(ZincPose.graph(rec))),
                    ZincPose.graph(ref),
                    ZincPose.graph(query))));
        phase = "pose";
        for (var result : results)
          writer.println(
              ZincPose.json.toJson(
                  Arrays.asList(
                      "pose",
                      result.getScore(),
                      result.getContributions() == null
                          ? null
                          : new TreeMap<>(result.getContributions()),
                      ZincPose.graph(result.getPose()))));
        writer.println(ZincPose.json.toJson(List.of("done", results.length)));
      } catch (Exception | AssertionError ex) {
        writer.println(
            ZincPose.json.toJson(List.of("error", phase, ex.getClass().getSimpleName())));
        ex.printStackTrace();
      }
      if (writer.checkError()) throw new IOException("write failed");
    }
  }
}
