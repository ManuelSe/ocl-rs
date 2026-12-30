import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.BitSet;

/** Positions refer to the input before canonicalization. Only local output contains IDCodes. */
class NciRoundTrip {
  static void require(boolean ok, String id) {
    if (!ok) throw new AssertionError(id);
  }

  static String observe(String id, String smiles, boolean coordinates) {
    var m = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES).parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperRings);
    String code = m.getIDCode();
    for (int mode = 1; mode <= 3; mode++) {
      var other = new StereoMolecule(m);
      int atoms = m.getAllAtoms(), bonds = m.getAllBonds();
      if ((mode & 1) != 0)
        for (int i = 0; i < atoms / 2; i++) other.swapAtoms(i, atoms - 1 - i);
      if ((mode & 2) != 0)
        for (int i = 0; i < bonds / 2; i++) other.swapBonds(i, bonds - 1 - i);
      for (int i = 0; i < atoms; i++) {
        int j = (mode & 1) != 0 ? atoms - 1 - i : i;
        require(m.getAtomicNo(i) == other.getAtomicNo(j)
            && m.getAtomCharge(i) == other.getAtomCharge(j), id);
      }
      for (int i = 0; i < bonds; i++) {
        int j = (mode & 2) != 0 ? bonds - 1 - i : i;
        require(m.getBondType(i) == other.getBondType(j), id);
        for (int end = 0; end < 2; end++) {
          int atom = m.getBondAtom(end, i);
          int expected = (mode & 1) != 0 ? atoms - 1 - atom : atom;
          require(other.getBondAtom(end, j) == expected, id);
        }
      }
      other.ensureHelperArrays(Molecule.cHelperRings);
      require(code.equals(other.getIDCode()), id);
    }
    var can = m.getCanonizer();
    int[] map = can.getGraphIndexes(), back = can.getGraphAtoms();
    var copy = new IDCodeParser(coordinates).getCompactMolecule(code);
    copy.ensureHelperArrays(Molecule.cHelperRings);
    if (coordinates) require(code.equals(copy.getIDCode()), id);
    require(m.getAllAtoms() == copy.getAllAtoms()
        && m.getAllBonds() == copy.getAllBonds() && map.length == m.getAllAtoms()
        && back.length == map.length, id);
    var out = new StringBuilder(id).append(' ').append(code);
    for (int i = 0; i < map.length; i++) {
      int j = map[i];
      require(back[j] == i && m.getAtomicNo(i) == copy.getAtomicNo(j)
          && m.getAtomMass(i) == copy.getAtomMass(j)
          && m.getAtomCharge(i) == copy.getAtomCharge(j)
          && m.getAtomRadical(i) == copy.getAtomRadical(j)
          && m.getImplicitHydrogens(i) == copy.getImplicitHydrogens(j)
          && m.isAromaticAtom(i) == copy.isAromaticAtom(j), id);
      out.append(' ').append(m.getAtomicNo(i)).append(':').append(m.getAtomCharge(i));
    }
    var visited = new BitSet();
    out.append(" |");
    for (int b = 0; b < m.getAllBonds(); b++) {
      int x = m.getBondAtom(0, b), y = m.getBondAtom(1, b);
      int c = copy.getBond(map[x], map[y]);
      require(c >= 0 && !visited.get(c) && m.isAromaticBond(b) == copy.isAromaticBond(c), id);
      visited.set(c);
      out.append(' ').append(Math.min(x, y)).append(':').append(Math.max(x, y))
          .append(':').append(m.getBondOrder(b)).append(':').append(copy.getBondOrder(c))
          .append(':').append(m.isAromaticBond(b) ? 1 : 0);
    }
    return out.toString();
  }

  public static void main(String[] args) throws IOException {
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = input.readLine()) != null; ) {
      String[] fields = line.split("\\s+");
      System.out.println(observe(fields[1], fields[0], args.length == 0));
    }
  }
}
