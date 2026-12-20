import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;

class RingCorpus {
  public static void main(String[] args) throws IOException {
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out =
        new PrintWriter(
            new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    var parser = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    for (String line; (line = in.readLine()) != null; ) {
      var mol = parser.parseMolecule(line);
      if (mol == null) throw new IllegalArgumentException(line);
      mol.ensureHelperArrays(Molecule.cHelperRings);
      StringBuilder atoms = new StringBuilder();
      for (int i = 0; i < mol.getAllAtoms(); i++) {
        if (mol.getAtomCharge(i) != 0 || mol.isAromaticAtom(i)) throw new AssertionError(line);
        atoms
            .append(mol.getAtomLabel(i))
            .append(mol.getImplicitHydrogens(i))
            .append(mol.getAtomRingSize(i));
      }
      String[] edges = new String[mol.getAllBonds()];
      for (int i = 0; i < edges.length; i++) {
        int a = mol.getBondAtom(0, i), b = mol.getBondAtom(1, i);
        if (mol.getBondOrder(i) != 1 || mol.isAromaticBond(i)) throw new AssertionError(line);
        edges[i] = Math.min(a, b) + "-" + Math.max(a, b) + ":" + mol.getBondRingSize(i);
      }
      Arrays.sort(edges);
      String id = mol.getIDCode();
      if (id == null || id.isEmpty()) throw new AssertionError(line);
      out.println(line + "\t" + atoms + "\t" + String.join(",", edges) + "\t" + id);
    }
    if (out.checkError()) throw new IOException("ring capture interrupted");
  }
}
