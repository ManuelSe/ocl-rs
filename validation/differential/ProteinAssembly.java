import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import com.actelion.research.chem.io.pdb.calc.AminoAcids;
import java.io.*;
import java.util.*;

public class ProteinAssembly {
  static String factor(Molecule3D m, int i) {
    try { return Double.toString(m.getAtomBfactor(i)); }
    catch (NullPointerException missing) { return "missing"; }
  }
  static int relative(StereoMolecule m) {
    int n = 0;
    for (int i=0; i<m.getAllAtoms(); i++) if (m.getAtomESRType(i) != Molecule.cESRTypeAbs) n++;
    return n;
  }

  static void report(Molecule3D m, PrintWriter out) {
    m.ensureHelperArrays(Molecule.cHelperRings);
    out.println("counts " + m.getAllAtoms() + " " + m.getAllBonds());
    for (int i=0; i<m.getAllAtoms(); i++) {
      out.println("a " + i + " " + m.getAtomicNo(i) + " " + m.getAtomCharge(i) + " "
          + m.getAtomRadical(i) + " " + m.getAtomMass(i) + " " + m.getAtomName(i) + " "
          + m.getAtomSequence(i) + " " + m.getAtomAmino(i) + " " + m.getResSequence(i) + " "
          + m.getAtomChainId(i) + " " + m.getAtomX(i) + " " + m.getAtomY(i) + " "
          + m.getAtomZ(i) + " " + m.getAllHydrogens(i) + " " + factor(m,i));
    }
    for (int i=0; i<m.getAllBonds(); i++)
      out.println("b " + i + " " + m.getBondAtom(0,i) + " " + m.getBondAtom(1,i) + " "
          + m.getBondType(i) + " " + m.getBondOrder(i));
  }

  public static void main(String[] args) throws Exception {
    try (PrintWriter out = new PrintWriter(args[0])) {
      for (String file : new String[]{args[1], args[2]}) {
        for (int mode=0; mode<5; mode++) {
          var e = file.endsWith("cif") ? MMCIFParser.parse(file) : new PDBFileParser().parse(new File(file));
          var residues = new LinkedHashMap<String,List<AtomRecord>>();
          for (var a : e.getAtomRecords()) if (!a.isHetAtom())
            residues.computeIfAbsent(a.getGroupName(), k -> new ArrayList<>()).add(a);
          int relative = 0, checked = 0;
          for (var rows : residues.values()) {
            var m = AminoAcids.createResidue(rows.get(0).getResName(), rows);
            if (m == null) throw new AssertionError("missing template");
            int groups = relative(m);
            relative += groups;
            if (List.of("SER","ALA","GLN","ASP","TRP","ARG").contains(rows.get(0).getResName())) {
              m.ensureHelperArrays(Molecule.cHelperCIP);
              if (groups != relative(m)) throw new AssertionError("helper change");
              for (int i=0; i<m.getAtoms(); i++) if ("CA".equals(m.getAtomName(i))) {
                if (m.getAtomCIPParity(i) != Molecule.cAtomCIPParitySorP)
                  throw new AssertionError(rows.get(0).getGroupName() + " configuration");
                checked++;
              }
            }
          }
          if (residues.size() != 223 || checked != 70) throw new AssertionError("residue selection");
          String key = (file.endsWith("cif") ? "cif" : "pdb") + " " + mode;
          try {
            var result = mode == 4 ? e.extractMols() : e.extractMols(mode >= 2, mode%2 == 1);
            var protein = result.get("protein").get(0);
            if (protein.getAllAtoms() < 1600 || result.get("ligand").get(0).getAllAtoms() != 9)
              throw new AssertionError(key);
            for (var k : List.of("protein","ligand","water")) {
              out.println(key + " " + k);
              for (var m : result.get(k)) report(m, out);
            }
            System.out.println(key + " " + residues.size() + " " + relative + " " + relative(protein)
                + " " + protein.getAllAtoms() + " " + protein.getAllBonds());
          } catch (IllegalArgumentException ex) {
            if (!"Too many ESR groups".equals(ex.getMessage())) throw ex;
            System.out.println(key + " " + residues.size() + " " + relative + " overflow");
          }
        }
      }
      if (out.checkError()) throw new IOException("output");
    }
  }
}
