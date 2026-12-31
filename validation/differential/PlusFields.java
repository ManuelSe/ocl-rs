import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import java.io.*;
import java.util.*;

public class PlusFields {
  static void run(String line, boolean reverse) {
    StringTokenizer tokens = new StringTokenizer(line);
    String key = tokens.nextToken() + " " + tokens.nextToken();
    int n = Integer.parseInt(tokens.nextToken()), edges = Integer.parseInt(tokens.nextToken());
    int[] z = new int[n], types = new int[n], order = new int[n];
    for (int[] row : new int[][] {z, types})
      for (int i = 0; i < n; i++) row[i] = Integer.parseInt(tokens.nextToken());
    var m = new StereoMolecule();
    for (boolean h : new boolean[] {false, true})
      for (int i = 0; i < n; i++) {
        int j = reverse ? n - i - 1 : i;
        if ((z[j] == 1) == h) order[j] = m.addAtom(z[j]);
      }
    for (int i = 0; i < edges; i++) {
      int a = order[Integer.parseInt(tokens.nextToken())],
          b = order[Integer.parseInt(tokens.nextToken())];
      m.addBond(
          reverse ? b : a,
          reverse ? a : b,
          switch (tokens.nextToken()) {
            case "1" -> Molecule.cBondTypeSingle;
            case "2" -> Molecule.cBondTypeDouble;
            default -> throw new AssertionError(key);
          });
    }
    for (int i : order) {
      m.setAtomX(i, Double.parseDouble(tokens.nextToken()));
      m.setAtomY(i, Double.parseDouble(tokens.nextToken()));
      m.setAtomZ(i, Double.parseDouble(tokens.nextToken()));
    }
    if (tokens.hasMoreTokens()) throw new AssertionError(key);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var typed = new MMFFMolecule(m);
    for (int i = 0; i < n; i++)
      if (typed.getAtomType(order[i]) != types[i]) throw new AssertionError(key + " type " + i);
    var options =
        Map.<String, Object>of(
            "angle bend",
            false,
            "bond stretch",
            false,
            "electrostatic",
            false,
            "out of plane",
            false,
            "stretch bend",
            false,
            "van der waals",
            false);
    for (String table : new String[] {MMFF94S, MMFF94SPLUS}) {
      var field = new ForceFieldMMFF94(m, table, options);
      double[] pos = new double[3 * n], g = new double[3 * n];
      field.getState(pos);
      double e = field.getTotalEnergy();
      if (e != field.getTotalEnergy(pos)) throw new AssertionError(key + " energy");
      double scale = field.updateGradient();
      field.addGradient(g);
      StringBuilder row =
          new StringBuilder(key + " " + reverse + " " + table + " " + e + " " + scale);
      for (int atom : order) for (int d = 0; d < 3; d++) row.append(' ').append(g[3 * atom + d]);
      System.out.println(row);
    }
  }

  public static void main(String[] args) throws Exception {
    ForceFieldMMFF94.initialize(MMFF94S);
    ForceFieldMMFF94.initialize(MMFF94SPLUS);
    BufferedReader input = new BufferedReader(new InputStreamReader(System.in));
    for (String s; (s = input.readLine()) != null; ) {
      run(s, false);
      run(s, true);
    }
  }
}
