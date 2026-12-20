import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.nio.file.*;
import java.util.*;

class NciValidation {
  private record Atom(String element, int abnormal, int occupied, int maximum) {}
  private record Row(String id, long seed, String status, int charge, List<Atom> unusual,
                     boolean excess, double closest, String identity) {}

  private static Row observe(String id, String smiles, long seed) {
    var parser = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    parser.setRandomSeed(seed);
    var m = Objects.requireNonNull(parser.parseMolecule(smiles), id);
    String status = "ok";
    try {
      m.validate();
    } catch (Exception e) {
      status = Objects.requireNonNull(e.getMessage(), id);
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int charge = 0;
    boolean excess = false;
    var unusual = new ArrayList<Atom>();
    for (int i = 0; i < m.getAtoms(); i++) {
      int abnormal = m.getAtomAbnormalValence(i);
      int occupied = m.getOccupiedValence(i);
      int maximum = m.getMaxValence(i);
      charge += m.getAtomCharge(i);
      excess |= occupied > maximum;
      if (abnormal != -1 || occupied > maximum)
        unusual.add(new Atom(m.getAtomLabel(i), abnormal, occupied, maximum));
    }
    double min = Double.POSITIVE_INFINITY;
    for (int i = 1; i < m.getAllAtoms(); i++)
      for (int j = 0; j < i; j++)
        min = Math.min(min, m.getAtomCoordinates(i).distance(m.getAtomCoordinates(j)));
    double ratio = m.getAllAtoms() < 2 ? -1 : min / m.getAverageBondLength();
    return new Row(id, seed, status, charge, unusual, excess, ratio, m.getIDCode());
  }

  public static void main(String[] args) throws Exception {
    var json = new Gson();
    for (String line : Files.readAllLines(Path.of(args[0]))) {
      var fields = line.trim().split("\\s+");
      System.out.println(json.toJson(observe(fields[1], fields[0], 20261219L)));
      if (fields[1].equals("2572"))
        for (long seed : new long[] {1, 8947552341793850120L})
          System.out.println(json.toJson(observe(fields[1], fields[0], seed)));
    }
  }
}
