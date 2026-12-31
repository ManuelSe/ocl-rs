import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;

class GrantNeighbors {
  private static String shell(StereoMolecule m, int a) {
    String[] around = new String[m.getConnAtoms(a)];
    for (int i = 0; i < around.length; i++) around[i] = m.getAtomLabel(m.getConnAtom(a, i));
    Arrays.sort(around);
    return m.getAtomMapNo(a) + ":" + m.getAtomLabel(a) + ":" + String.join(".", around);
  }

  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = reader.readLine()) != null; ) {
      String[] parts = line.split("\t", -1);
      int site = Integer.parseInt(parts[1]);
      var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
      parser.setRandomSeed(19);
      var rxn = parser.parseReaction(parts[2]);
      for (int i = 0; i < rxn.getMolecules(); i++)
        rxn.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
      String smiles = IsomericSmilesCreator.createReactionSmiles(rxn);
      parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
      parser.setRandomSeed(19);
      rxn = parser.parseReaction(smiles);
      int count = 0;
      for (int i = 0; i < rxn.getReactants(); i++) {
        StereoMolecule m = rxn.getReactant(i);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        for (int a = 0; a < m.getAtoms(); a++)
          if (m.getAtomMapNo(a) == site) {
            if (m.getAtomicNo(a) != 6 || m.getConnAtoms(a) != 3 || m.getImplicitHydrogens(a) != 1)
              throw new AssertionError();
            int[] order = new int[3];
            for (int j = 0; j < 3; j++) order[j] = m.getConnAtom(a, j);
            Arrays.sort(order);
            System.out.println(
                String.join(
                    "\t",
                    parts[0],
                    parts[1],
                    Integer.toString(m.getAtomParity(a)),
                    shell(m, order[0]),
                    shell(m, order[1]),
                    shell(m, order[2])));
            count++;
          }
      }
      if (count != 1) throw new AssertionError();
    }
  }
}
