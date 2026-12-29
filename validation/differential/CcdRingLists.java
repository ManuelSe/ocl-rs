import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.RingHelper;
import com.actelion.research.chem.StereoMolecule;
import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.List;

/** Atom and bond sequences in projection indices. Run via the hash-checked driver. */
class CcdRingLists {
  record Cycle(int[] atoms, int[] bonds) {}

  static Cycle[] project(CcdShortcuts.Input row, boolean reverse) {
    var mol = new StereoMolecule();
    int n = row.atoms().length;
    int[] map = new int[n], atom = new int[n], bond = new int[row.bonds().length];
    Arrays.fill(map, -1);
    for (int i = 0; i < n; i++) {
      int k = reverse ? n - 1 - i : i;
      var a = row.atoms()[k];
      if (a[0] == 1) continue;
      int j = mol.addAtom(a[0].intValue());
      map[k] = j;
      atom[j] = k;
      if (a[2] != null) mol.setAtomCharge(j, a[2].intValue());
    }
    for (int k = 0; k < bond.length; k++) {
      int[] pair = row.bonds()[k];
      int i = map[pair[0]], j = map[pair[1]];
      if (i < 0 || j < 0) continue;
      int type =
          switch (pair[2]) {
            case 1 -> Molecule.cBondTypeSingle;
            case 2 -> Molecule.cBondTypeDouble;
            case 3 -> Molecule.cBondTypeTriple;
            default -> throw new AssertionError("bond order");
          };
      bond[mol.addBond(i, j, type)] = k;
    }
    mol.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (mol.getAtoms() != mol.getAllAtoms() || mol.getBonds() != mol.getAllBonds())
      throw new AssertionError("unexpected hydrogen");
    var rings = new RingHelper(mol).getRingCollection();
    var result = new Cycle[rings.getSize()];
    for (int k = 0; k < result.length; k++) {
      result[k] =
          new Cycle(
              Arrays.stream(rings.getRingAtoms(k)).map(i -> atom[i]).toArray(),
              Arrays.stream(rings.getRingBonds(k)).map(i -> bond[i]).toArray());
    }
    return result;
  }

  public static void main(String[] args) throws Exception {
    Gson gson = new Gson();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8));
    for (String line; (line = input.readLine()) != null; ) {
      var row = gson.fromJson(line, CcdShortcuts.Input.class);
      System.out.println(gson.toJson(List.of(row.id(), project(row, false), project(row, true))));
    }
    if (System.out.checkError()) throw new AssertionError("incomplete");
  }
}
