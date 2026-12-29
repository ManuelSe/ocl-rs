import static com.actelion.research.chem.CanonizerUtil.IDCODE_TYPE.NOSTEREO_TAUTOMER;

import com.actelion.research.chem.*;
import java.util.*;

class TautomerBalance {
  // Carbon, nitrogen, oxygen, halogens and an unbound sodium cation.
  // Each inventory is compared independently against a hand-specified formula.
  private record Case(
      String smiles,
      int ordinary,
      int d,
      int t,
      int narrow,
      int full,
      boolean extended,
      boolean isotopeLoss) {
    Case(String smiles, int ordinary, int d, int t, int narrow, int full) {
      this(smiles, ordinary, d, t, narrow, full, false, false);
    }
  }

  private static final Case[] INPUTS = {
    new Case("N#CC(C)C", 7, 0, 0, 2, 2),
    new Case("N#CC1CCCCC1", 11, 0, 0, 2, 2),
    new Case("N#CC(C)(C)C", 9, 0, 0, 1, 1),
    new Case("N#CC(F)(F)F", 0, 0, 0, 1, 1),
    new Case("N#CCCO", 5, 0, 0, 2, 3),
    new Case("[15N]#C[13CH2]CC(F)(F)F", 4, 0, 0, 2, 3),
    new Case("N#CCC[N+](C)(C)C.[Cl-]", 13, 0, 0, 2, 3),
    new Case("C[N+]#CC", 6, 0, 0, 2, 3),
    new Case("O=C=CC(C)C", 8, 0, 0, 1, 2),
    new Case("O=C=C(C)C", 6, 0, 0, 1, 1),
    new Case("N#CC([2H])([2H])CCO", 5, 2, 0, 2, 3),
    new Case("N#CC([2H])([3H])CCO", 5, 1, 1, 2, 3),
    new Case("N#CC([3H])([3H])CCO", 5, 0, 2, 2, 3),
    new Case("[2H]N([2H])C#CC[N+](C)(C)C.[Cl-]", 11, 2, 0, 3, 3, false, true),
    new Case("[3H]N([3H])C#CC[N+](C)(C)C.[Cl-]", 11, 0, 2, 3, 3, false, true),
    new Case("N#CCC#N", 2, 0, 0, 3, 6),
    new Case("N#CC([2H])([2H])C#N", 0, 2, 0, 3, 6),
    new Case("N#CCCC#N", 4, 0, 0, 6, 20, true, false),
    new Case("N#CC([2H])([2H])C([2H])([2H])C#N", 0, 4, 0, 6, 20, true, false),
    new Case("N#CCCC(=O)N", 6, 0, 0, 9, 15, true, false),
    new Case("N#CCCC(=O)OC", 7, 0, 0, 6, 10, true, false),
    new Case("N#CCCC(=O)[O-].[Na+]", 4, 0, 0, 6, 10, true, false),
  };

  static void check(boolean ok, String label) {
    if (!ok) throw new AssertionError(label);
  }

  static String key(StereoMolecule m) {
    return Objects.requireNonNull(CanonizerUtil.getIDCode(m, NOSTEREO_TAUTOMER, false));
  }

  static int capacity(int z, int q) {
    return switch (z) {
      case 6 -> 4;
      case 7 -> 3 + q;
      case 8 -> 2 + q;
      case 9, 17 -> 1 + q;
      case 11 -> 0;
      default -> throw new AssertionError("element " + z);
    };
  }

  private static class Skeleton {
    final SortedMap<Integer, Integer> limits = new TreeMap<>();
    final SortedMap<Integer, String> atoms = new TreeMap<>();
    final SortedMap<Integer, Integer> bonds = new TreeMap<>();
    int h, d, t;
    boolean balanced = true;

    Skeleton(StereoMolecule m) {
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      for (int i = 0; i < m.getAllAtoms(); i++) {
        int z = m.getAtomicNo(i), q = m.getAtomCharge(i), mass = m.getAtomMass(i);
        if (z == 1) {
          if (mass == 2) d++;
          else if (mass == 3) t++;
          else h++;
          continue;
        }
        int id = m.getAtomMapNo(i);
        check(id != 0 && atoms.put(id, z + "/" + q + "/" + mass) == null, "map");
        int val = capacity(z, q);
        limits.put(id, val);
        int occupied = m.getImplicitHydrogens(i);
        h += occupied;
        for (int j = 0; j < m.getAllConnAtoms(i); j++) {
          int neighbour = m.getConnAtom(i, j);
          int other = m.getAtomMapNo(neighbour), order = m.getConnBondOrder(i, j);
          occupied += order;
          if (other > id) bonds.put(100 * id + other, order);
        }
        if (occupied != val) balanced = false;
      }
    }

    boolean conserves(Case c) {
      return balanced && h == c.ordinary && d == c.d && t == c.t;
    }

    String orders() {
      return bonds.values().toString();
    }

    // A valence upper bound, independent of any transfer rules.
    Set<String> possibilities() {
      Set<String> result = new TreeSet<>();
      enumerate(
          new ArrayList<>(bonds.keySet()),
          new ArrayList<>(),
          bonds.values().stream().mapToInt(i -> i).sum(),
          result);
      return result;
    }

    void enumerate(List<Integer> edges, List<Integer> assigned, int remaining, Set<String> result) {
      int index = assigned.size();
      if (index == edges.size()) {
        if (remaining == 0) result.add(assigned.toString());
        return;
      }
      int edge = edges.get(index), a = edge / 100, b = edge % 100;
      int max = Math.min(3, Math.min(limits.get(a), limits.get(b)));
      for (int k = 1; k <= max && remaining - k >= edges.size() - index - 1; k++) {
        limits.merge(a, -k, Integer::sum);
        limits.merge(b, -k, Integer::sum);
        assigned.add(k);
        enumerate(edges, assigned, remaining - k, result);
        assigned.remove(index);
        limits.merge(a, k, Integer::sum);
        limits.merge(b, k, Integer::sum);
      }
    }
  }

  static String run(Case c, String mode, boolean reuse) {
    var m = new SmilesParser().parseMolecule(c.smiles);
    m.ensureHelperArrays(Molecule.cHelperRings);
    int id = 0;
    for (int i = 0; i < m.getAllAtoms(); i++)
      if (m.getAtomicNo(i) != 1) m.setAtomMapNo(i, ++id, false);
    String expected = key(m);
    var original = new Skeleton(m);
    check(original.conserves(c), c.smiles + " input");
    var possible = original.possibilities();
    var seen = new TreeSet<String>();
    var helper = new TautomerHelper(m);
    int different = 0, invalid = 0, asymmetric = 0;
    StereoMolecule next, container = reuse ? new StereoMolecule() : null;
    while ((next = helper.getNextTautomer(container)) != null) {
      var now = new Skeleton(next);
      check(
          original.atoms.equals(now.atoms) && original.bonds.keySet().equals(now.bonds.keySet()),
          "framework " + c.smiles);
      check(seen.add(now.orders()), "duplicate " + c.smiles);
      if (!possible.contains(now.orders()) || !now.conserves(c)) invalid++;
      if (!key(next).equals(expected)) different++;
      var restart = new TautomerHelper(next);
      boolean returns = false;
      StereoMolecule other;
      while ((other = restart.getNextTautomer(null)) != null)
        if (new Skeleton(other).orders().equals(original.orders())) returns = true;
      if (!returns) asymmetric++;
    }
    check(
        seen.size() == helper.getTautomerCount() && seen.contains(original.orders()),
        "input retention");
    int count = mode.equals("corrected") ? c.full : c.narrow;
    check(count == seen.size(), c.smiles + " expected " + count + " observed " + seen.size());
    int losses = mode.equals("legacy") && c.isotopeLoss ? 1 : 0;
    check(invalid == losses, c.smiles + " invalid " + invalid);
    if (mode.equals("corrected") && !c.extended)
      check(different == 0 && asymmetric == 0, "direct transfer " + c.smiles);
    if (mode.equals("corrected") && c.extended)
      check(different > 0 && asymmetric > 0, "review remaining longer-path limitation " + c.smiles);
    if (c.smiles.equals("N#CCCC#N") || c.smiles.equals("N#CCC#N")) {
      check(possible.size() == c.full, "independent valence count");
      if (mode.equals("corrected")) check(seen.equals(possible), "mapped assignment set");
    }
    if (!reuse)
      System.out.printf(
          "%s %d %d %d %d %d%n",
          c.smiles, possible.size(), seen.size(), invalid, different, asymmetric);
    return seen + "/" + invalid + "/" + different + "/" + asymmetric;
  }

  public static void main(String[] args) {
    check(Set.of("legacy", "narrow", "corrected").contains(args[0]), "mode");
    System.out.println("SMILES valence emitted invalid differentID oneWay");
    for (Case c : INPUTS)
      check(run(c, args[0], false).equals(run(c, args[0], true)), c.smiles + " output container");
  }
}
