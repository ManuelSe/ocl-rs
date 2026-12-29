import com.actelion.research.chem.IDCodeParser;
import com.actelion.research.chem.Molecule;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.HashSet;

/** Emit the graph of each distinct IDCode without assuming atom order. */
class BridgeDecoder {
  public static void main(String[] args) throws Exception {
    var parser = new IDCodeParser(false);
    var seen = new HashSet<String>();
    try (var in = Files.newBufferedReader(Path.of(args[0]), StandardCharsets.US_ASCII);
         var out = Files.newBufferedWriter(Path.of(args[1]), StandardCharsets.US_ASCII)) {
      for (String line; (line = in.readLine()) != null; ) {
        String code = line.substring(line.lastIndexOf('\t') + 1);
        if (!seen.add(code)) continue;
        var m = parser.getCompactMolecule(code);
        m.ensureHelperArrays(Molecule.cHelperRings);
        if (m.getAllAtoms() != 14 || m.getAllBonds() != 15 || m.isFragment())
          throw new AssertionError(code);
        out.write(code + "\t");
        for (int i = 0; i < 14; i++) {
          if (m.getAtomCharge(i) != 0 || m.getAtomMass(i) != 0 || m.getAtomRadical(i) != 0)
            throw new AssertionError(code);
          out.write(m.getAtomLabel(i));
        }
        for (int i = 0; i < 15; i++) {
          if (m.getBondOrder(i) != 1 || m.isDelocalizedBond(i)) throw new AssertionError(code);
          out.write("\t" + m.getBondAtom(0, i) + "," + m.getBondAtom(1, i));
        }
        out.write("\n");
      }
    }
  }
}
