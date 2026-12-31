import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Development panel of rooted trees with one carbon-13 site and one terminal N or O. */
public class LabelledTrees {
  static final IDCodeParserWithoutCoordinateInvention PARSER = new IDCodeParserWithoutCoordinateInvention();
  static String context;

  static void check(boolean ok, String what) {
    if (!ok) throw new AssertionError(context + " " + what);
  }

  static StereoMolecule make(int[] parents, int element, int charge, int mark, boolean reverse) {
    int n = parents.length;
    var m = new StereoMolecule(n + 1, n);
    for (int i = 0; i <= n; i++) {
      int v = reverse ? n - i : i;
      m.addAtom(v == n ? element : 6);
      if (v == mark) m.setAtomMass(i, 13);
      if (v == n) m.setAtomCharge(i, charge);
    }
    for (int i = 0; i < n; i++) {
      if (reverse) m.addBond(n - parents[n - i - 1], i + 1, 1);
      else m.addBond(i, parents[i], 1);
    }
    return m;
  }

  static String carbon(StereoMolecule m, int at, int parent, boolean[] seen) {
    check(!seen[at], "cycle");
    seen[at] = true;
    int degree = m.getConnAtoms(at);
    check(m.getAtomicNo(at) == 6 && m.getAtomCharge(at) == 0 && m.getAtomRadical(at) == 0,
          "carbon state");
    check(degree <= 4 && m.getImplicitHydrogens(at) == 4 - degree, "carbon valence");
    int mass = m.getAtomMass(at);
    check(mass == 0 || mass == 13, "carbon mass");
    var children = new ArrayList<String>(3);
    for (int i = 0; i < degree; i++) {
      check(m.getConnBondOrder(at, i) == 1, "bond order");
      int v = m.getConnAtom(at, i);
      if (v != parent) children.add(carbon(m, v, at, seen));
    }
    Collections.sort(children);
    return (mass == 13 ? "X" : "C") + String.join("", children) + ")";
  }

  static String shape(StereoMolecule m, int n, int element, int charge) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    check(!m.isFragment() && m.getAllAtoms() == n + 1 && m.getAllBonds() == n, "counts");
    int anchor = -1;
    for (int i = 0; i <= n; i++)
      if (m.getAtomicNo(i) == element) anchor = i;
    check(anchor >= 0 && m.getConnAtoms(anchor) == 1 && m.getAtomMass(anchor) == 0
          && m.getAtomCharge(anchor) == charge && m.getAtomRadical(anchor) == 0, "anchor");
    check(m.getImplicitHydrogens(anchor) == (element == 8 ? 1 : 2) + charge, "protonation");
    boolean[] seen = new boolean[n + 1];
    seen[anchor] = true;
    String word = carbon(m, m.getConnAtom(anchor, 0), anchor, seen);
    for (boolean found : seen) check(found, "disconnected");
    return word;
  }

  static void series(int[] parents, String[] words, int element) {
    int n = parents.length;
    var m = make(parents, element, 0, -1, false);
    m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
    int[] orbit = new int[n];
    for (int i = 0; i < n; i++) orbit[i] = m.getSymmetryRank(i);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++)
        check((orbit[i] == orbit[j]) == words[i].equals(words[j]), "site symmetry");
    String original = m.getIDCode();
    check(original != null, "unmarked ID");
    for (int i = 0; i < n; i++) {
      m.setAtomMass(i, 13);
      String neutral = null;
      for (int q : new int[]{0, element == 8 ? -1 : 1}) {
        context = Arrays.toString(parents) + " site=" + i + " element=" + element + " charge=" + q;
        if (q != 0) m.setAtomCharge(n, q);
        String id = m.getIDCode();
        check(id != null && !id.equals(original) && !id.equals(neutral), "identity");
        check(words[i].equals(shape(m, n, element, q)), "edited tree");
        var fresh = make(parents, element, q, i, true);
        fresh.ensureHelperArrays(Molecule.cHelperCIP);
        check(id.equals(fresh.getIDCode()), "reverse order or helper history");
        var back = PARSER.getCompactMolecule(id);
        check(words[i].equals(shape(back, n, element, q)), "decoded tree");
        check(id.equals(new Canonizer(back).getIDCode()), "round trip");
        if (q == 0) neutral = id;
        System.out.println(n + "\t" + element + "\t" + q + "\t" + words[i] + "\t" + id);
      }
      m.setAtomCharge(n, 0);
      check(neutral.equals(m.getIDCode()), "charge restoration");
      m.setAtomMass(i, 0);
      check(original.equals(m.getIDCode()), "isotope restoration");
    }
  }

  public static void main(String[] args) throws Exception {
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = input.readLine()) != null; ) {
      String[] fields = line.split("\t");
      int[] parents = Arrays.stream(fields[0].split(",")).mapToInt(Integer::parseInt).toArray();
      String[] words = fields[1].split(",");
      context = fields[0];
      check(words.length == parents.length, "labels");
      series(parents, words, 8);
      series(parents, words, 7);
    }
    check(!System.out.checkError(), "write");
  }
}
