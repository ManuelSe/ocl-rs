import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;
import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

class QuinoneOrders {
  record Entry(String id, double[][] atoms, int[][] edges, int[][] sites) {}

  static void test(Entry e) throws Exception {
    var atoms = new ArrayList<Integer>();
    for (int i = 0; i < e.atoms.length; i++)
      if (e.atoms[i][0] != 1) atoms.add(i);
    var order = new ArrayList<>(atoms);
    Random random = new Random(7301);
    for (int trial = 0; trial < 32; trial++) {
      if (trial == 1) Collections.reverse(order);
      if (trial >= 2) Collections.shuffle(order, random);
      for (int mode = 0; mode < 3; mode++) {
        var m = new Molecule3D();
        int[] index = new int[e.atoms.length];
        for (int role : order) {
          double[] a = e.atoms[role];
          int atom = index[role] = m.addAtom((int) a[0]);
          m.setAtomCharge(atom, (int) a[2]);
          m.getAtomCoordinates(atom).set(a[3], a[4], a[5]);
        }
        if (mode != 2)
          for (int i = 0; i < e.edges.length; i++) {
            int[] edge = e.edges[mode == 0 ? i : e.edges.length - i - 1];
            m.addBond(index[edge[0]], index[edge[1]], 1);
          }
        new BondOrderCalculator(m).calculateBondOrders();
        m.ensureHelperArrays(Molecule.cHelperRings);
        var difference = new StringBuilder();
        boolean[][] expected = new boolean[e.atoms.length][e.atoms.length];
        for (int[] edge : e.edges) expected[edge[0]][edge[1]] = true;
        for (int i : atoms) for (int j : atoms) if (i < j) {
          boolean linked = m.getBond(index[i], index[j]) >= 0;
          if (linked != expected[i][j])
            difference.append(linked ? "+" : "-").append(i).append(":").append(j);
        }
        StringBuilder values = new StringBuilder();
        for (int[] pair : e.sites) {
          int bond = m.getBond(index[pair[0]], index[pair[1]]);
          values.append(bond < 0 ? "-" : Integer.toString(m.getBondOrder(bond)));
        }
        System.out.println(e.id + " " + trial + " " + mode + " " + (difference.length() == 0 ? "=" : difference) + " " + values);
      }
    }
  }

  public static void main(String[] args) throws Exception {
    var gson = new Gson();
    for (String line : Files.readAllLines(Path.of(args[0]))) test(gson.fromJson(line, Entry.class));
  }
}
