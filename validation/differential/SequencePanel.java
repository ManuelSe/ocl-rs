import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;

class SequencePanel {
  static void synthetic(PrintWriter out) throws Exception {
    for (int n : new int[] {-2, 0, 7, 9999})
      for (int mode = 0; mode < 3; mode++)
        for (String i : new String[] {"", "A", "B", "Z"})
          for (String j : new String[] {"", "A", "B", "Z"}) {
            if (i.equals(j)) continue;
            for (int boundary = 0; boundary < (mode == 0 ? 3 : 2); boundary++) {
              boolean found =
                  PdbSequenceTest.link(
                      mode != 0, i, j, n, n, mode == 2, boundary == 2, boundary == 1);
              out.println(
                  "pair "
                      + n
                      + " "
                      + mode
                      + " "
                      + (i.isEmpty() ? "_" : i)
                      + " "
                      + (j.isEmpty() ? "_" : j)
                      + " "
                      + boundary
                      + " "
                      + found);
            }
          }
  }

  public static void main(String[] args) throws Exception {
    try (var out = new PrintWriter(args[2])) {
      synthetic(out);
      for (String f : new String[] {args[0], args[1]}) {
        boolean cif = f.endsWith("cif");
        for (int mode = 0; mode < 5; mode++) {
          var e = cif ? MMCIFParser.parse(f) : new PDBFileParser().parse(new File(f));
          var groups = mode == 4 ? e.extractMols() : e.extractMols(mode >= 2, mode % 2 == 1);
          var m = groups.get("protein").get(0);
          m.ensureHelperArrays(Molecule.cHelperCIP);
          out.println(
              "assembly "
                  + (cif ? "cif" : "pdb")
                  + " "
                  + mode
                  + " "
                  + groups.get("water").size()
                  + " "
                  + groups.get("ligand").size());
          for (int i = 0; i < m.getAllAtoms(); i++)
            out.println(
                "atom "
                    + m.getAtomSequence(i)
                    + " "
                    + m.getAtomicNo(i)
                    + " "
                    + m.getAtomX(i)
                    + " "
                    + m.getAtomY(i)
                    + " "
                    + m.getAtomZ(i));
          for (int i = 0; i < m.getAllBonds(); i++)
            out.println(
                "bond "
                    + m.getBondAtom(0, i)
                    + " "
                    + m.getBondAtom(1, i)
                    + " "
                    + m.getBondOrder(i));
        }
      }
      if (out.checkError()) throw new IOException();
    }
  }
}
