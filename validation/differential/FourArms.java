import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;

class FourArms {
  static int helper;

  static String describe(StereoMolecule mol, int[] map, int cycles) {
    mol.ensureHelperArrays(helper);
    if (mol.getAllAtoms() != map.length || mol.getAllBonds() != map.length - 1 + cycles)
      throw new AssertionError("chain size");
    boolean[] seen = new boolean[map.length];
    StringBuilder atoms = new StringBuilder();
    StringBuilder flags = new StringBuilder();
    StringBuilder parity = new StringBuilder();
    for (int i = 0; i < map.length; i++) {
      int a = map[i];
      if (seen[a] || mol.getAtomCharge(a) != 0 || mol.isAromaticAtom(a))
        throw new AssertionError("atom map or charge");
      seen[a] = true;
      atoms
          .append(mol.getAtomLabel(a))
          .append(mol.getImplicitHydrogens(a))
          .append(mol.getAtomRingSize(a));
      flags.append(mol.isAtomStereoCenter(a) ? 1 : 0);
      flags.append(mol.isAtomParityPseudo(a) ? "p" : "-").append(mol.getAtomESRType(a));
      parity.append(mol.getAtomParity(a));
    }
    String[] edges = new String[mol.getAllBonds()];
    int[] inverse = new int[map.length];
    for (int i = 0; i < map.length; i++) inverse[map[i]] = i;
    for (int i = 0; i < edges.length; i++) {
      int a = inverse[mol.getBondAtom(0, i)], b = inverse[mol.getBondAtom(1, i)];
      if (mol.getBondOrder(i) != 1 || mol.isAromaticBond(i)) throw new AssertionError("bond order");
      edges[i] = Math.min(a, b) + "-" + Math.max(a, b) + ":" + mol.getBondRingSize(i);
    }
    Arrays.sort(edges);
    return atoms
        + "\t"
        + String.join(",", edges)
        + "\t"
        + parity
        + "\t"
        + flags
        + "\t"
        + (mol.getChirality() & ~Molecule.cChiralityIsomerCountMask);
  }

  public static void main(String[] args) throws IOException {
    if (args.length != 1) throw new IllegalArgumentException();
    int cycles = 0;
    helper =
        switch (args[0]) {
          case "cip" -> Molecule.cHelperCIP;
          case "all" -> Molecule.cHelperAll;
          default -> throw new IllegalArgumentException();
        };
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out =
        new PrintWriter(
            new BufferedWriter(new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    var parser = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    var decoder = new IDCodeParser();
    for (String line; (line = in.readLine()) != null; ) {
      var mol = parser.parseMolecule(line);
      if (mol == null) throw new IllegalArgumentException(line);
      int[] order = new int[mol.getAllAtoms()];
      Arrays.setAll(order, i -> i);
      String original = describe(mol, order, cycles);
      String code = mol.getIDCode();
      int[] map = mol.getCanonizer().getGraphIndexes();
      var decoded = decoder.getCompactMolecule(code);
      out.println(
          line
              + "\t"
              + original
              + "\t"
              + code
              + "\t"
              + Arrays.toString(map)
              + "\t"
              + describe(decoded, map, cycles)
              + "\t"
              + decoded.getIDCode());
    }
    if (out.checkError()) throw new IOException("chain replay interrupted");
  }
}
