import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;
import java.io.*;
import java.util.*;

public class TreeOrders {
  static String evaluate(String line, int mode) throws Exception {
    StringTokenizer t = new StringTokenizer(line);
    t.nextToken();
    int n = Integer.parseInt(t.nextToken());
    int[] z = new int[n], index = new int[n], original = new int[n];
    double[][] xyz = new double[n][3];
    for (int i = 0; i < n; i++) {
      z[i] = Integer.parseInt(t.nextToken());
      for (int j = 0; j < 3; j++) {
        String value = t.nextToken();
        if (value.equals("None")) {
          if (z[i] != 1 || (mode & 2) != 0) return "missing";
        } else xyz[i][j] = Double.parseDouble(value);
      }
    }
    Molecule3D m = new Molecule3D();
    Arrays.fill(index, -1);
    for (int group = 0; group <= ((mode >> 1) & 1); group++)
      for (int k = 0; k < n; k++) {
        int i = (mode & 4) != 0 && group == 0 ? n - 1 - k : k;
        if ((z[i] == 1) != (group == 1)) continue;
        int a = m.addAtom(z[i]);
        index[i] = a;
        original[a] = i;
        double[] p = xyz[i];
        boolean moved = (mode & 8) != 0;
        m.setAtomX(a, moved ? p[1] + 2 : p[0]);
        m.setAtomY(a, moved ? p[2] - 3 : p[1]);
        m.setAtomZ(a, moved ? p[0] + 4 : p[2]);
      }
    for (int k = 1; k < n; k++) {
      int a = index[Integer.parseInt(t.nextToken())], b = index[Integer.parseInt(t.nextToken())];
      if ((mode & 1) == 0 && a >= 0 && b >= 0) m.addBond(a, b, 1);
    }
    if (t.hasMoreTokens()) throw new IllegalArgumentException();
    int size = m.getAllAtoms();
    new BondOrderCalculator(m).calculateBondOrders();
    if (size != m.getAllAtoms()) throw new AssertionError("atom loss");
    List<String> data = new ArrayList<>();
    for (int j = 0; j < size; j++) {
      int i = original[j];
      if (m.getAtomicNo(j) != z[i]) throw new AssertionError("permutation");
      if (m.getAtomCharge(j) != 0) data.add(i + "=" + m.getAtomCharge(j));
    }
    for (int b = 0; b < m.getAllBonds(); b++) {
      int l = original[m.getBondAtom(0, b)], r = original[m.getBondAtom(1, b)];
      data.add(Math.min(l, r) + "-" + Math.max(l, r) + "=" + m.getBondOrder(b));
    }
    Collections.sort(data);
    return String.join(" ", data);
  }

  public static void main(String[] args) throws IOException {
    PrintStream out = System.out;
    System.setOut(System.err);
    BufferedReader in = new BufferedReader(new InputStreamReader(System.in));
    String line;
    while ((line = in.readLine()) != null) {
      for (int mode = 0; mode < 16; mode++) {
        String key = line.substring(0, line.indexOf(' ')) + " " + mode + " ";
        try {
          out.println(key + evaluate(line, mode));
        } catch (Exception ex) {
          out.println(key + "!" + ex.getClass().getName());
          ex.printStackTrace();
        }
      }
    }
  }
}
