import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class SequenceProbe {
  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in));
    for (String line; (line = reader.readLine()) != null; ) {
      long seed = Long.parseLong(line);
      for (String smiles : args) {
        var mol = new SmilesParser().parseMolecule(smiles);
        var generator = new ConformerGenerator(seed, null, false);
        if (!generator.initializeConformers(
            mol, ConformerGenerator.STRATEGY_PURE_RANDOM, 400, false)) {
          throw new IllegalStateException(line + " " + smiles);
        }
        for (int step = 1; step <= 5; step++) {
          var conf = generator.getNextConformer();
          if (conf == null) {
            System.out.println(step + " " + line + " " + smiles + " END");
            continue;
          }
          var m = conf.getMolecule();
          m.ensureHelperArrays(Molecule.cHelperNeighbours);
          if (m.getAtoms() != 4 || m.getBonds() != 3) throw new IllegalStateException(smiles);
          var row = new StringBuilder(line).append(' ').append(smiles);
          for (int i = 0; i < 4; i++) {
            var p = conf.getCoordinates(i);
            row.append(' ').append(m.getAtomicNo(i));
            row.append(' ').append(p.x).append(' ').append(p.y).append(' ').append(p.z);
          }
          for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++) {
              int bond = m.getBond(i, j);
              row.append(' ').append(bond == -1 ? 0 : m.getBondOrder(bond));
            }
          System.out.println(step + " " + row);
        }
      }
    }
  }
}
