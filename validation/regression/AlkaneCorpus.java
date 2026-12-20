import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

class AlkaneCorpus {
  private static int[] shuffle(int n, SplittableRandom random) {
    int[] order = new int[n];
    for (int i = 0; i < n; i++) {
      int j = random == null ? i : random.nextInt(i + 1);
      order[i] = order[j];
      order[j] = i;
    }
    return order;
  }

  private static StereoMolecule build(int[] parents, SplittableRandom random) {
    int n = parents.length;
    var mol = new StereoMolecule(n, n);
    int[] atoms = shuffle(n, random);
    for (int i = 0; i < n; i++) mol.addAtom(6);
    for (int edge : shuffle(n - 1, random)) {
      int a = atoms[edge + 1], b = atoms[parents[edge + 1]];
      if (random == null || random.nextBoolean()) mol.addBond(a, b, 1);
      else mol.addBond(b, a, 1);
    }
    mol.ensureHelperArrays(Molecule.cHelperRings);
    for (int i = 1; i < n; i++)
      if (mol.getBond(atoms[i], atoms[parents[i]]) < 0) throw new AssertionError("edge");
    return mol;
  }

  // A rooted tree is characterized by the sorted multiset of its child codes.
  private static String rooted(StereoMolecule mol, int atom, int parent, boolean[] seen) {
    if (seen[atom]) throw new AssertionError("cycle");
    seen[atom] = true;
    int degree = mol.getConnAtoms(atom);
    if (degree > 4
        || mol.getImplicitHydrogens(atom) != 4 - degree
        || mol.getAtomicNo(atom) != 6
        || mol.getAtomCharge(atom) != 0
        || mol.getAtomRadical(atom) != 0
        || mol.getAtomMass(atom) != 0) throw new AssertionError("carbon state");
    var children = new ArrayList<String>();
    for (int i = 0; i < degree; i++) {
      if (mol.getConnBondOrder(atom, i) != 1) throw new AssertionError("bond order");
      int other = mol.getConnAtom(atom, i);
      if (other != parent) children.add(rooted(mol, other, atom, seen));
    }
    Collections.sort(children);
    return "(" + String.join("", children) + ")";
  }

  // Compare unrooted trees without using the centroid chosen by the generator.
  private static String tree(StereoMolecule m, int n) {
    m.ensureHelperArrays(Molecule.cHelperRings);
    if (m.getAllAtoms() != n || m.getAllBonds() != n - 1 || m.getImplicitHydrogens() != 2 * n + 2)
      throw new AssertionError("formula");
    String best = null;
    for (int i = 0; i < n; i++) {
      String code = rooted(m, i, -1, new boolean[n]);
      if (code.length() != 2 * n) throw new AssertionError("disconnected");
      if (best == null || code.compareTo(best) < 0) best = code;
    }
    return best;
  }

  private static void challenge() {
    var chain = build(new int[] {-1, 0, 1, 2}, null);
    var branch = build(new int[] {-1, 0, 1, 1}, null);
    if (tree(chain, 4).equals(tree(branch, 4)) || chain.getIDCode().equals(branch.getIDCode()))
      throw new AssertionError("different C4 connectivities");
    for (int change = 0; change < 3; change++) {
      var variant = new StereoMolecule(chain);
      if (change == 0) variant.setAtomMass(0, 13);
      if (change == 1) variant.setBondType(0, Molecule.cBondTypeDouble);
      if (change == 2) variant.setAtomCharge(1, 1);
      try {
        tree(variant, 4);
      } catch (AssertionError expected) {
        if (!Set.of("carbon state", "formula", "bond order").contains(expected.getMessage()))
          throw expected;
        continue;
      }
      throw new AssertionError("missed control " + change);
    }
  }

  public static void main(String[] args) throws IOException {
    challenge();
    var input = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
    var parser = new IDCodeParserWithoutCoordinateInvention();
    int trials = Integer.parseInt(args[0]), ordinal = 0;
    Set<String> unique = new HashSet<>();
    for (String line; (line = input.readLine()) != null; ordinal++) {
      int[] parents = Arrays.stream(line.split(",")).mapToInt(Integer::parseInt).toArray();
      var random = new SplittableRandom(20261220L + ordinal);
      int n = parents.length;
      var mol = build(parents, null);
      String code = mol.getIDCode();
      String shape = tree(mol, n);
      if (!unique.add(shape)) throw new AssertionError("duplicate tree " + ordinal);
      var back = parser.getCompactMolecule(code);
      if (!shape.equals(tree(back, n)) || !code.equals(new Canonizer(back).getIDCode()))
        throw new AssertionError("decode " + ordinal + " " + line);
      for (int i = 1; i < trials; i++) {
        if (!code.equals(build(parents, random).getIDCode()))
          throw new AssertionError("permutation " + ordinal + " " + i + " " + line);
      }
      System.out.println(ordinal + "\t" + n + "\t" + code);
    }
  }
}
