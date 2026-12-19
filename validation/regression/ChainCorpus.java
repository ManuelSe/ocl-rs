import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;

class ChainCorpus {
  public static void main(String[] args) throws IOException {
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var parser = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    for (String s; (s = input.readLine()) != null; ) {
      var m = parser.parseMolecule(s);
      if (m == null) throw new IllegalArgumentException(s);
      m.ensureHelperArrays(Molecule.cHelperRings);
      var h = new StringBuilder();
      for (int i = 0; i < m.getAtoms(); i++) {
        if (!s.substring(i, i + 1).equals(m.getAtomLabel(i))) throw new AssertionError(s);
        h.append(m.getImplicitHydrogens(i));
        if (i > 0 && m.getBondOrder(m.getBond(i - 1, i)) != 1) throw new AssertionError(s);
      }
      System.out.println(s + "\t" + h + "\t" + m.getBonds() + "\t" + m.getIDCode());
    }
  }
}
