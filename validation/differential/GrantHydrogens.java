import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.contrib.HydrogenHandler;
import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

public class GrantHydrogens {
  private static List<int[]> observe(StereoMolecule m, int helper) {
    m.ensureHelperArrays(helper);
    var values = new ArrayList<int[]>();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int map = m.getAtomMapNo(i);
      if (map == 0) continue;
      int count = 0;
      for (int j = 0; j < m.getAllConnAtoms(i); j++) {
        int a = m.getConnAtom(i, j);
        if (m.getAtomicNo(a) == 1) {
          if (m.getConnBondOrder(i,j) != 1 || m.getAllConnAtoms(a) != 1
              || m.getAtomCharge(a) != 0 || m.getAtomMass(a) != 0)
            throw new IllegalStateException("unexpected hydrogen");
          count++;
        }
      }
      values.add(new int[] {map, m.getAllHydrogens(i), m.getImplicitHydrogens(i),
          m.getExplicitHydrogens(i), count});
    }
    values.sort(Comparator.comparingInt(v -> v[0]));
    return values;
  }

  public static void main(String[] args) throws Exception {
    Gson gson = new Gson();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = input.readLine()) != null; ) {
      String[] row = line.split("\t", -1);
      List<Object> result = new ArrayList<>();
      result.add(row[0]);
      try {
        var parser = new SmilesParser();
        parser.setRandomSeed(19);
        var m = new StereoMolecule();
        parser.parse(m, row[1]);
        result.add(observe(m, Molecule.cHelperNeighbours));
        result.add(observe(m, Molecule.cHelperCIP));
        HydrogenHandler.addImplicitHydrogens(m);
        result.add(observe(m, Molecule.cHelperNeighbours));
        result.add(observe(m, Molecule.cHelperCIP));
        m.removeExplicitHydrogens(true);
        result.add(observe(m, Molecule.cHelperNeighbours));
        result.add(observe(m, Molecule.cHelperCIP));
      } catch (Exception | AssertionError ex) {
        result.add(ex.getClass().getSimpleName());
      }
      System.out.println(gson.toJson(result));
    }
  }
}
