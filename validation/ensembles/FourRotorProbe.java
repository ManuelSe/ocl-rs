import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.conf.Conformer;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class FourRotorProbe {
  private static void emit(int mode, int slot, long seed, String smiles, Conformer conf) {
    var row =
        new StringBuilder()
            .append(mode)
            .append(' ')
            .append(slot)
            .append(' ')
            .append(seed)
            .append(' ')
            .append(smiles);
    if (conf == null) {
      System.out.println(row.append(" exhausted"));
      return;
    }
    var m = conf.getMolecule();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (m.getAtoms() != 7 || m.getBonds() != 6) throw new IllegalStateException(smiles);
    for (int i = 0; i < 7; i++) {
      var p = conf.getCoordinates(i);
      row.append(' ').append(m.getAtomicNo(i));
      row.append(' ').append(p.x).append(' ').append(p.y).append(' ').append(p.z);
    }
    for (int i = 0; i < 7; i++)
      for (int j = i + 1; j < 7; j++) {
        int bond = m.getBond(i, j);
        row.append(' ').append(bond < 0 ? 0 : m.getBondOrder(bond));
      }
    System.out.println(row);
  }

  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in));
    for (String line; (line = reader.readLine()) != null; ) {
      long seed = Long.parseLong(line);
      for (int mode :
          new int[] {
            ConformerGenerator.STRATEGY_PURE_RANDOM, ConformerGenerator.STRATEGY_ADAPTIVE_RANDOM
          }) {
        for (String smiles : args) {
          var molecule = new SmilesParser().parseMolecule(smiles);
          var generator = new ConformerGenerator(seed, null, false);
          if (!generator.initializeConformers(molecule, mode, 400, false)) {
            throw new IllegalStateException(line + " " + smiles);
          }
          if (generator.getRotatableBondCount() != 4
              || generator.getPotentialConformerCount() != 81)
            throw new IllegalStateException("unexpected torsion space");
          boolean exhausted = false;
          for (int slot = 1; slot <= 82; slot++) {
            var frame = exhausted ? null : generator.getNextConformer();
            emit(mode, slot, seed, smiles, frame);
            exhausted = frame == null;
          }
        }
      }
    }
  }
}
