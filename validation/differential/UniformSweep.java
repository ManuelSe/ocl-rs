import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.io.*;

public class UniformSweep {
  static String read(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int n = m.getAtoms() / 2;
    int[] ring = new int[n];
    int start = 0;
    while (m.getAtomicNo(start) != 6) start++;
    ring[0] = start;
    for (int i = 1; i < n; i++) {
      int current = ring[i - 1];
      for (int j = 0; j < 3; j++) {
        int other = m.getConnAtom(current, j);
        if (m.getAtomicNo(other) == 6 && (i == 1 || ring[i - 2] != other)) {
          ring[i] = other;
          break;
        }
      }
    }
    String s = "";
    for (int i = 0; i < n; i++) {
      int c = ring[i], l = ring[(i + n - 1) % n], r = ring[(i + 1) % n], f = -1;
      for (int j = 0; j < 3; j++) {
        int other = m.getConnAtom(c, j);
        if (m.getAtomicNo(other) == 9) f = other;
      }
      if (f < 0 || m.getBond(c, r) < 0 || m.getBond(c, l) < 0) throw new AssertionError();
      int p = m.getAtomParity(c);
      if (p != 1 && p != 2) throw new AssertionError();
      s += ((p == 2) ^ (l > f) ^ (l > r) ^ (f > r)) ? "1" : "0";
    }
    return s;
  }

  private static void check(boolean condition) {
    if (!condition) throw new AssertionError();
  }

  private static StereoMolecule parse(String s, boolean explicit) {
    var parser =
        new SmilesParser(
            SmilesParser.SMARTS_MODE_IS_SMILES
                | (explicit ? SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT : 0));
    parser.setRandomSeed(19);
    var m = parser.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  public static void main(String[] args) throws IOException {
    var input = new BufferedReader(new InputStreamReader(System.in));
    for (String s; (s = input.readLine()) != null; ) {
      var m = parse(s, false);
      int n = m.getAtoms() / 2;
      int stereo = 0;
      for (int j = 0; j < m.getAtoms(); j++) if (m.isAtomStereoCenter(j)) stereo++;
      check(m.getStereoCenterCount() == stereo);
      var id = m.getIDCode();
      var d = new IDCodeParser(false).getCompactMolecule(id);
      String before = read(d);
      d.ensureHelperArrays(cHelperCIP);
      var a = new IDCodeParser().getCompactMolecule(id);
      a.ensureHelperArrays(cHelperCIP);
      check(read(d).equals(read(a)) && d.getIDCode().equals(a.getIDCode()));
      String export = IsomericSmilesCreator.createSmiles(m);
      String reread = parse(export, false).getIDCode();
      String explicit = "-";
      if (n <= 10) {
        var withH = parse(s, true);
        check(withH.getAllAtoms() == 3 * n);
        check(withH.getChirality() == m.getChirality() && withH.getStereoCenterCount() == stereo);
        explicit = withH.getIDCode();
      }
      System.out.println(
          String.join(
              "\t",
              s,
              Integer.toString(m.getChirality()),
              Integer.toString(stereo),
              read(m),
              before,
              read(d),
              id,
              d.getIDCode(),
              export,
              reread,
              explicit));
    }
    check(!System.out.checkError());
  }
}
