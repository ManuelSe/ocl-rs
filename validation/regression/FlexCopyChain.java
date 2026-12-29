import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.MODE_HARD_PPPOINTS;
import static com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator.getSubFragment;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;

public final class FlexCopyChain {
  // Cl- . O=C(N)CC[NH2+]C. Atom indices identify the sites even after reordering.
  static final int[] ATOM = {1, 3, 4, 6};
  static final int[] ROLE = {ACCEPTOR_ID, DONOR_ID, LIPO_ID, CHARGE_POS_ID};
  // Synthetic ruler distances for two ensembles, in half angstrom steps.
  static final int[][] X = {{0, 4, 6, 11}, {0, 4, 7, 12}};
  static int pathExceptions;
  static final Map<String, Integer> missed = new LinkedHashMap<>();

  static void result(String id, boolean ok) {
    missed.merge(id, ok ? 0 : 1, Integer::sum);
  }

  static void require(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  static int site(MolDistHistViz v, int i) {
    int[] a = v.getNode(i).getArrayIndexOriginalAtoms();
    require(a.length == 1);
    int k = Arrays.binarySearch(ATOM, a[0]);
    require(k >= 0 && v.getNode(i).getInteractionType(0) == ROLE[k]);
    return k;
  }

  static int bin(int e, int a, int b) {
    return Math.abs(X[e][a] - X[e][b]);
  }

  static byte[] hist(int a, int b) {
    byte[] h = new byte[80];
    for (int e = 0; e < 2; e++) h[bin(e, a, b)] += 50;
    return h;
  }

  static MolDistHistViz parent() {
    var m = new Molecule3D();
    for (int z : new int[] {17, 8, 6, 7, 6, 6, 7, 6}) m.addAtom(z);
    m.setAtomCharge(0, -1);
    m.setAtomCharge(6, 1);
    m.addBond(1, 2, 2);
    for (int i = 3; i < 8; i++) m.addBond(i == 4 ? 2 : i - 1, i, 1);
    var v = new MolDistHistViz(4, m);
    v.setModeFlexophore(MODE_HARD_PPPOINTS);
    for (int k = 0; k < 4; k++) {
      var p = new PPNodeViz();
      p.add(ROLE[k]);
      p.addIndexOriginalAtom(ATOM[k]);
      p.setCoordinates(X[0][k] / 2., 0, 0);
      p.realize();
      v.addNode(p);
      for (int j = 0; j < k; j++) v.setDistHist(j, k, hist(j, k));
    }
    v.realize();
    return v;
  }

  static void annotate(MolDistHistViz v) {
    int n = v.getNumPPNodes();
    List<double[][]> tables = List.of(new double[n][n], new double[n][n]);
    for (int i = 0; i < n; i++) {
      int k = site(v, i);
      if (k % 2 == 0) v.addMandatoryPharmacophorePoint(i);
      v.setNodeWeight(i, (k + 2) * 0.5);
      for (int j = 0; j < n; j++)
        for (int e = 0; e < 2; e++) tables.get(e)[i][j] = bin(e, k, site(v, j)) * 0.5;
    }
    v.setDistanceTables(tables);
  }

  static boolean annotations(MolDistHistVizFrag f) {
    var tables = f.getDistanceTables();
    boolean ok = tables != null && tables.size() == 2;
    for (int i = 0; i < 3; i++) {
      int k = site(f, i);
      ok &=
          f.isMandatoryPharmacophorePoint(i) == (k % 2 == 0)
              && f.getWeightPharmacophorePoint(i) == (k + 2) * 0.5;
      for (int j = 0; j < 3; j++) {
        int l = site(f, j);
        if (i != j) require(Arrays.equals(hist(k, l), f.getDistHist(i, j)));
        for (int e = 0; e < 2 && ok; e++) ok = tables.get(e)[i][j] == bin(e, k, l) * 0.5;
      }
    }
    return ok;
  }

  static boolean aligned(MolDistHistViz p, MolDistHistVizFrag f) {
    int[] indices = f.getArrIndexParentNodes();
    for (int i = 0; i < 3; i++)
      if (indices == null || site(p, indices[i]) != site(f, i)) return false;
    return true;
  }

  static boolean roles(MolDistHistViz v) {
    for (int i = 0; i < v.getNumPPNodes(); i++) {
      int k = site(v, i);
      if (v.getNode(i).getModeFlexophore() != MODE_HARD_PPPOINTS
          || v.isAcceptor(i) != (k == 0)
          || v.isAliphatic(i) != (k == 2)) return false;
    }
    return true;
  }

  static void exercise(int[] selection) {
    var p = parent();
    var target = new MolDistHistViz();
    p.copy(target);
    result("targetRole", roles(target));
    int[] request = selection.clone();
    var f = getSubFragment(target, request);
    require(Arrays.equals(request, selection));
    for (int i : selection) {
      int hits = 0;
      for (int j = 0; j < 3; j++) if (site(p, i) == site(f, j)) hits++;
      require(hits == 1);
    }
    result("fragmentRole", roles(f));
    result("maskRole", roles(p.copy(new boolean[] {true, true, true, true})));
    annotate(f);
    require(annotations(f));
    int[] initial = f.getArrIndexParentNodes().clone();
    Arrays.fill(request, 0);
    result("request", aligned(p, f));
    // Recreate to keep external edits separate from later permutation checks.
    f = getSubFragment(target, selection.clone());
    annotate(f);
    var g = f.copy();
    g.swapNodes(0, 2);
    result("mapping", aligned(p, g));
    result("annotations", annotations(g));
    g.canonize();
    require(Arrays.equals(initial, f.getArrIndexParentNodes()));
    require(annotations(f));
    g.swapNodes(0, 1);
    var m = g.getMolDistHist();
    result("projection", annotations(g));
    result("chain", annotations(g) && aligned(p, g) && roles(g));
    int[][] atoms = new int[3][];
    for (int i = 0; i < 3; i++) {
      atoms[i] = g.getNode(i).getArrayIndexOriginalAtoms();
      require(m.getNode(i).getInteractionType(0) == ROLE[site(g, i)]);
    }
    m.setNodeAtoms(atoms);
    var codec = new MolDistHistEncoder();
    var decoded = codec.decode(codec.encode(m));
    require(Arrays.deepEquals(atoms, decoded.getNodeAtoms()));
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++)
        require(Arrays.equals(hist(site(g, i), site(g, j)), decoded.getDistHist(i, j)));
    var compact = decoded.copy();
    result("compact", Arrays.deepEquals(atoms, compact.getNodeAtoms()));
    if (compact.getNodeAtoms() != null) {
      var round = codec.decode(codec.encode(compact));
      require(Arrays.deepEquals(atoms, round.getNodeAtoms()));
      compact.getNodeAtoms()[0][0] = 99;
      require(Arrays.deepEquals(atoms, decoded.getNodeAtoms()));
    }
    // All triplets contain an amide site plus a chain site.
    try {
      var sub = g.getMoleculeRemovedUnrelatedAtoms();
      boolean[] present = new boolean[4];
      for (int i = 0; i < 3; i++) present[site(g, i)] = true;
      int count = 0, charge = 0, oxygen = 0, nitrogen = 0;
      for (int i = 0; i < sub.getAllAtoms(); i++) {
        count++;
        charge += sub.getAtomCharge(i);
        if (sub.getAtomicNo(i) == 8) oxygen++;
        if (sub.getAtomicNo(i) == 7) nitrogen++;
      }
      result(
          "path",
          count == (present[3] ? (present[2] ? 5 : 6) : 4)
              && sub.getAllBonds() == count - 1
              && charge == (present[3] ? 1 : 0)
              && oxygen == (present[0] ? 1 : 0)
              && nitrogen == (present[1] ? 1 : 0) + (present[3] ? 1 : 0));
    } catch (ArrayIndexOutOfBoundsException e) {
      if (!e.getStackTrace()[0].getMethodName().equals("getAtomsOnPath")) throw e;
      pathExceptions++;
      result("path", false);
    }
    require(p.getMolecule().getAllAtoms() == 8);
    // Probe the inherited destination overload on two different fragments.
    var other = getSubFragment(p, new int[] {0, 1, 2});
    if (selection[0] == 3 || selection[1] == 3 || selection[2] == 3) {
      f.copy(other);
      result("reuse", aligned(p, other));
    }
  }

  public static void main(String[] args) {
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++)
        for (int c = 0; c < 4; c++) if (a != b && a != c && b != c) exercise(new int[] {a, b, c});
    System.out.println(missed + " pathExceptions=" + pathExceptions);
    if (args.length == 1) {
      // Recheck observations against named proposal combinations. No flag is a survey.
      int mask = Integer.parseInt(args[0]);
      require(mask >= 0 && mask <= 31);
      expect("targetRole", mask, 6, 24);
      expect("fragmentRole", mask, 14, 24);
      expect("maskRole", mask, 10, 24);
      expect("request", mask, 8, 24);
      expect("mapping", mask, 8, 20);
      expect("annotations", mask, 6, 24);
      expect("projection", mask, 4, 24);
      expect("chain", mask, 14, 24);
      expect("compact", mask, 1, 24);
      expect("path", mask, 4, 24);
      expect("reuse", mask, 24, (mask & 16) == 0 ? 18 : 15);
    } else require(args.length == 0);
  }

  static void expect(String id, int mask, int dependencies, int prior) {
    int expected = (mask & dependencies) == dependencies ? 0 : prior;
    if (missed.get(id) != expected)
      throw new AssertionError(id + " expected " + expected + " misses");
  }
}
