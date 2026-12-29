import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

public class CcdMMFF {
  static String observe(
      String key, int[] elements, int[] charges, int[][] bonds, int mode, Tables tables)
      throws Exception {
    int n = elements.length;
    StereoMolecule source = new StereoMolecule();
    int[] index = new int[n];
    for (int atomClass : new int[] {0, 1}) {
      for (int k = 0; k < n; k++) {
        int i = (mode & 1) == 0 ? k : n - k - 1;
        if ((elements[i] == 1 ? 1 : 0) == atomClass) {
          index[i] = source.addAtom(elements[i]);
          if (charges[i] != 0) source.setAtomCharge(index[i], charges[i]);
        }
      }
    }
    boolean flip = mode >= 2;
    for (int k = 0; k < bonds.length; k++) {
      int[] bond = bonds[flip ? bonds.length - 1 - k : k];
      int order =
          bond[2] == 1
              ? Molecule.cBondTypeSingle
              : bond[2] == 2 ? Molecule.cBondTypeDouble : Molecule.cBondTypeTriple;
      source.addBond(index[bond[flip ? 1 : 0]], index[bond[flip ? 0 : 1]], order);
    }
    source.ensureHelperArrays(Molecule.cHelperCIP);
    MMFFMolecule m = new MMFFMolecule(source);
    if (m.getAllAtoms() != n) throw new AssertionError(key);
    for (int[] bond : bonds) {
      int i = m.getBond(index[bond[0]], index[bond[1]]);
      if (i < 0 || m.getBondOrder(i) != bond[2]) throw new AssertionError("edge " + key);
    }
    double[] formal = Charge.getFormalCharges(m), q = Charge.getCharges(tables, m);
    StringBuilder out = new StringBuilder();
    for (int i = 0; i < n; i++) {
      int j = index[i];
      if (m.getAtomicNo(j) != elements[i]
          || m.getAtomCharge(j) != charges[i]
          || m.getImplicitHydrogens(j) != 0) throw new AssertionError("atom " + key);
      out.append(" ")
          .append(m.getAtomType(j))
          .append(",")
          .append(formal[j])
          .append(",")
          .append(q[j]);
    }
    return out.toString();
  }

  public static void main(String[] args) throws Exception {
    Tables tables = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    BufferedReader reader =
        new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    for (String line; (line = reader.readLine()) != null; ) {
      StringTokenizer t = new StringTokenizer(line);
      String key = t.nextToken();
      int[] elements = new int[Integer.parseInt(t.nextToken())];
      int[] charges = new int[elements.length];
      for (int i = 0; i < elements.length; i++) {
        String field = t.nextToken();
        int split = field.indexOf(':');
        if (split < 0) elements[i] = Integer.parseInt(field);
        else {
          elements[i] = Integer.parseInt(field.substring(0, split));
          charges[i] = Integer.parseInt(field.substring(split + 1));
        }
      }
      int[][] bonds = new int[t.countTokens() / 3][3];
      for (int[] bond : bonds)
        for (int k = 0; k < 3; k++) bond[k] = Integer.parseInt(t.nextToken());
      if (t.hasMoreTokens()) throw new AssertionError(key);
      for (int mode = 0; mode < 4; mode++) {
        String value;
        try {
          value = observe(key, elements, charges, bonds, mode, tables);
        } catch (Exception e) {
          value = " error=" + e.getClass().getSimpleName();
        }
        System.out.println(key + " " + mode + value);
      }
    }
  }
}
