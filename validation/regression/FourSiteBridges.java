import com.actelion.research.chem.Canonizer;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import java.io.*;
import java.nio.charset.StandardCharsets;

/** Two hubs and three internally disjoint paths, with all hydrogens implicit. */
class FourSiteBridges {
  private static int index(int i, boolean reverse) {
    return reverse ? 13 - i : i;
  }

  static void emit(String key, boolean reverse, PrintWriter out) {
    if (key.length() != 14) throw new IllegalArgumentException(key);
    var mol = new StereoMolecule(14, 15);
    for (int i = 0; i < 14; ++i) {
      char label = key.charAt(index(i, reverse));
      int element = "CNO".indexOf(label);
      if (element < 0) throw new IllegalArgumentException(key);
      mol.addAtom(6 + element);
    }
    for (int i = 0; i < 15; ++i) {
      int edge = reverse ? 14 - i : i;
      int base = 2 + 4 * (edge / 5);
      int k = edge % 5;
      int a = index(k == 0 ? 0 : base + k - 1, reverse);
      int b = index(k == 4 ? 1 : base + k, reverse);
      if (mol.addBond(reverse ? b : a, reverse ? a : b, 1) != i)
        throw new IllegalStateException(key);
    }
    mol.ensureHelperArrays(Molecule.cHelperRings);
    var h = new StringBuilder();
    for (int i = 0; i < 14; ++i) {
      int a = index(i, reverse);
      h.append(mol.getImplicitHydrogens(a));
      if (mol.getAtomRingSize(a) != 10 || mol.isAromaticAtom(a)
          || mol.getAtomCharge(a) != 0 || key.charAt(i) != mol.getAtomLabel(a).charAt(0))
        throw new IllegalStateException(key + " atom " + a);
    }
    for (int b = 0; b < 15; ++b) {
      if (mol.getBondRingSize(b) != 10 || mol.isAromaticBond(b) || mol.getBondOrder(b) != 1)
        throw new IllegalStateException(key + " bond " + b);
    }
    String id = new Canonizer(mol, Canonizer.NEGLECT_ANY_STEREO_INFORMATION).getIDCode();
    if (id == null || id.isEmpty()) throw new IllegalStateException(key);
    out.println(key + "\t" + h + "\t" + id);
  }

  public static void main(String[] args) throws Exception {
    boolean reverse = Boolean.parseBoolean(args[0]);
    var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var out = new PrintWriter(new BufferedWriter(
        new OutputStreamWriter(System.out, StandardCharsets.US_ASCII)));
    for (String line; (line = in.readLine()) != null; ) emit(line, reverse, out);
    if (out.checkError()) throw new IOException("capture interrupted");
  }
}
