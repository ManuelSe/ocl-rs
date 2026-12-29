import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.io.*;

public class CcdNitro {
  record Row(String id, int[][] atoms, int[][] bonds, int n, int[] o) {}
  record Result(String id, int mode, boolean success, int[] charges, int[] orders) {}

  static Result run(Row row, int mode) {
    boolean encoded = mode >= 4;
    var m = new StereoMolecule();
    int[] map = new int[row.atoms.length];
    for (int j = 0; j < map.length; j++) {
      int i = (mode & 1) == 0 ? j : map.length - 1 - j;
      map[i] = m.addAtom(row.atoms[i][0]);
      if (!encoded) m.setAtomCharge(map[i], row.atoms[i][2]);
    }
    for (int j = 0; j < row.bonds.length; j++) {
      int[] b = row.bonds[(mode & 2) == 0 ? j : row.bonds.length - 1 - j];
      int x = b[0] == row.n ? b[1] : b[1] == row.n ? b[0] : -1;
      int type = encoded && (x == row.o[0] || x == row.o[1])
          ? Molecule.cBondTypeDelocalized
          : switch (b[2]) {
            case 1 -> Molecule.cBondTypeSingle;
            case 2 -> Molecule.cBondTypeDouble;
            case 3 -> Molecule.cBondTypeTriple;
            default -> throw new IllegalArgumentException();
          };
      m.addBond(map[b[0]], map[b[1]], type);
    }
    // Neighbour preparation can move explicit hydrogens to the end.
    int[] moved = m.getHandleHydrogenMap();
    for (int i = 0; i < map.length; i++) map[i] = moved[map[i]];
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    boolean ok = new AromaticityResolver(m).locateDelocalizedDoubleBonds(null, encoded, true);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int[] charges = new int[map.length];
    for (int i = 0; i < map.length; i++) {
      if (m.getAtomicNo(map[i]) != row.atoms[i][0]) throw new IllegalStateException(row.id);
      charges[i] = m.getAtomCharge(map[i]);
    }
    int[] orders = new int[2];
    for (int i = 0; i < 2; i++) orders[i] = m.getBondOrder(m.getBond(map[row.n], map[row.o[i]]));
    return new Result(row.id, mode, ok, charges, orders);
  }

  public static void main(String[] args) throws IOException {
    var gson = new Gson();
    var in = new BufferedReader(new InputStreamReader(System.in));
    for (String line; (line = in.readLine()) != null; ) {
      var row = gson.fromJson(line, Row.class);
      for (int mode = 0; mode < 8; mode++) System.out.println(gson.toJson(run(row, mode)));
    }
  }
}
