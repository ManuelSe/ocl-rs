import com.actelion.research.chem.SmilesParser;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class ReturnStopProbe {
  public static void main(String[] args) throws Exception {
    var reader = new BufferedReader(new InputStreamReader(System.in));
    for (String line; (line = reader.readLine()) != null; ) {
      String[] row = line.split(" ");
      var g = new ConformerGenerator(Long.parseLong(row[0]), null, false);
      var m = new SmilesParser().parseMolecule(row[2]);
      if (!g.initializeConformers(m, Integer.parseInt(row[1]), 400, false))
        throw new IllegalArgumentException(line);
      int returned = 0;
      while (g.getNextConformer() != null) {
        if (++returned >= 10) throw new IllegalStateException(line);
      }
      var s = g.getTorsionSetStrategy();
      System.out.println(line + " " + returned + " " + g.getConformerCount() + " "
          + g.getPotentialConformerCount() + " " + s.getPermutationCount() + " "
          + s.getTorsionSetCount() + " " + s.getFailureCount());
    }
  }
}
