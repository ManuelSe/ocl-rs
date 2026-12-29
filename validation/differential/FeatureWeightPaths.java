import static com.actelion.research.chem.ExtendedMoleculeFunctions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorWeightsHelper;
import com.actelion.research.chem.descriptor.flexophore.redgraph.*;
import java.util.*;

/** Standalone comparison of local functional groups and descriptors on the same graphs. */
public class FeatureWeightPaths {
  private static final DescriptorWeightsHelper WEIGHTS = new DescriptorWeightsHelper();
  private static final SubGraphExtractor EXTRACT = new SubGraphExtractor();
  private static final Map<String, Integer> failures = new TreeMap<>(), trials = new TreeMap<>();

  private static void check(String key, boolean ok) {
    int index = trials.merge(key, 1, Integer::sum);
    if (!ok) {
      failures.merge(key, 1, Integer::sum);
      if (Boolean.getBoolean("feature.events")) System.err.println(key + " " + index);
    }
  }

  private static void label(Molecule3D m, boolean reverse, boolean h, int attach) {
    if (h) m.addBond(attach, m.addAtom(1), Molecule.cBondTypeSingle);
    for (int i = 0; i < m.getAllAtoms(); i++) m.setAtomMapNo(i, i + 1, false);
    if (reverse) {
      for (int i = 0; i < m.getAllAtoms() / 2; i++) m.swapAtoms(i, m.getAllAtoms() - 1 - i);
    }
  }

  private static Molecule3D cycle(int variant) {
    var m = new Molecule3D();
    for (int i = 0; i < 6; i++) m.addAtom(6);
    for (int i = 0; i < 6; i++)
      m.addBond(
          i, (i + 1) % 6, variant == i % 2 ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
    return m;
  }

  // The aromatic fraction of a benzene with 0..6 terminal methyls is never below half.
  private static void methyls(int mask, int variant, boolean reverse, int helper) {
    var m = cycle(variant);
    for (int i = 0; i < 6; i++)
      if ((mask & (1 << i)) != 0) m.addBond(i, m.addAtom(6), Molecule.cBondTypeSingle);
    label(m, reverse, false, 0);
    m.ensureHelperArrays(helper);
    boolean aromatic = variant != 2;
    int n = 6 + Integer.bitCount(mask);
    check("ringAtoms", getNumAliphaticRingAtoms(m, 6) == (aromatic ? 0 : 6));
    var chosen = EXTRACT.extractAliphaticRingsAndEndStandingAliphaticGroups(m);
    check(
        "ringSelection",
        aromatic ? chosen.isEmpty() : chosen.size() == 1 && chosen.get(0).getNumIndices() == n);
    int[] weights = WEIGHTS.calcCategory4WeightsFlexophore(m);
    check("singleGroup", weights.length == n && Arrays.stream(weights).allMatch(w -> w == 2));
  }

  // Each chain contributes one terminal group of two atoms, with distinct paths to the ring.
  private static void arms(int a, int b, int position, boolean reverse, boolean h, int helper) {
    var m = cycle(2);
    for (int anchor : new int[] {0, 1}) {
      int atom = anchor == 0 ? 0 : position;
      for (int i = 0; i < (anchor == 0 ? a : b); i++) {
        int next = m.addAtom(6);
        m.addBond(atom, next, Molecule.cBondTypeSingle);
        atom = next;
      }
    }
    int n = 6 + a + b;
    label(m, reverse, h, n - 1);
    m.ensureHelperArrays(helper);
    int[] weights = WEIGHTS.calcCategory4WeightsFlexophore(m);
    boolean ok = weights.length == n;
    BitSet labels = new BitSet();
    for (int i = 0; i < weights.length; i++) {
      int k = m.getAtomMapNo(i) - 1;
      labels.set(k);
      boolean terminal = (k >= 6 + a - 2 && k < 6 + a) || k >= n - 2;
      ok &= weights[i] == (terminal ? 2 : 1);
    }
    if (labels.cardinality() != n || labels.length() != n)
      throw new AssertionError("atom identity");
    check(position == 0 ? "sharedAnchor" : "differentAnchors", ok);
    check("linkerCount", getNumAliphaticRingAtoms(m, 6) == 6 && getNumIsopropyl(m) == 0);
  }

  // Use a dioxolane ring. One carbon has two oxygen neighbours and two others share a bond.
  private static void feature(String tail, boolean reverse, boolean h, int helper) {
    var m = new Molecule3D(new SmilesParser().parseMolecule("C1OCC(" + tail + ")O1"));
    label(m, reverse, h, 2);
    m.ensureHelperArrays(helper);
    String id = new Canonizer(new StereoMolecule(m)).getIDCode();
    for (int pass = 0; pass < 2; pass++) {
      if (pass == 1) WEIGHTS.calcCategory4WeightsFlexophore(m);
      check("skeleton", !isCarbonOnlyConnected2Hetero(m));
      check("cycle", getNumAliphaticRingAtoms(m, 6) == 3 && getNumAliphaticRingAtoms(m, 8) == 2);
      check("branch", getNumIsopropyl(m) == (tail.equals("C(C)C") ? 1 : 0));
      check("cyano", getNumCyanoGroups(m) == (tail.contains("#") ? 1 : 0));
      check("carboxy", getNumCarboxy(m) == (tail.startsWith("C(=O)O") ? 1 : 0));
      check("alcohol", getNumAlcoholicOxygen(m) == (tail.equals("CO") ? 1 : 0));
      int amides = 0;
      for (int i = 0; i < m.getBonds(); i++) if (m.isAmideTypeBond(i)) amides++;
      int expected =
          switch (tail) {
            case "C(=O)N", "C(=S)N" -> 1;
            case "C(=N)N" -> 2;
            default -> 0;
          };
      check("amide", amides == expected);
      check("identity", id.equals(new Canonizer(m).getIDCode()));
    }
  }

  // These are graph controls for a bond-order guard, without implying molecular stability.
  private static void valence() {
    for (int element : new int[] {5, 7})
      for (int charge : new int[] {0, 1})
        for (int[] orders : new int[][] {{1, 1, 1, 1, 1}, {1, 2, 2}, {1, 1, 1}, {1, 2}}) {
          int sum = Arrays.stream(orders).sum();
          for (int center = 0; center <= orders.length; center++) {
            StereoMolecule m = new StereoMolecule();
            for (int i = 0; i <= orders.length; i++) m.addAtom(i == center ? element : 6);
            m.setAtomCharge(center, charge);
            for (int i = 0; i < orders.length; i++)
              m.addBond(
                  center,
                  (center + 1 + i) % (orders.length + 1),
                  orders[i] == 1 ? Molecule.cBondTypeSingle : Molecule.cBondTypeDouble);
            m.ensureHelperArrays(Molecule.cHelperNeighbours);
            check(
                "valence",
                containsFiveBindingNitrogenWithoutCharge(m)
                    == (element == 7 && sum == 5 && charge == 0));
          }
        }
  }

  public static void main(String[] args) {
    valence();
    for (int helper : new int[] {Molecule.cHelperRings, Molecule.cHelperCIP})
      for (boolean reverse : new boolean[] {false, true}) {
        for (int mask = 0; mask < 64; mask++)
          for (int variant = 0; variant < 3; variant++) methyls(mask, variant, reverse, helper);
        for (boolean h : new boolean[] {false, true}) {
          for (int a = 2; a <= 4; a++)
            for (int b = 2; b <= 4; b++)
              for (int position = 0; position < 6; position++)
                arms(a, b, position, reverse, h, helper);
          for (String tail :
              List.of(
                  "CC",
                  "C(C)C",
                  "C#N",
                  "[N+]#[C-]",
                  "C(=O)O",
                  "C(=O)OC",
                  "C(=O)C",
                  "C=O",
                  "CO",
                  "C(=O)N",
                  "C(=S)N",
                  "C(=N)N",
                  "C=N")) feature(tail, reverse, h, helper);
        }
      }
    System.out.println(trials);
    System.out.println(failures);
    if (!failures.isEmpty() && !Arrays.equals(args, new String[] {"observe"}))
      throw new AssertionError(failures);
  }
}
