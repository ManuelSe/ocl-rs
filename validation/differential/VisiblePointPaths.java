import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.*;
import static com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator.getSubFragment;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;

/** Follow labeled sites through two selections, a copy, and a compact projection. */
public class VisiblePointPaths {
  private static final Map<String, Integer> checks = new TreeMap<>(), failed = new TreeMap<>();
  private static final int[] ATOM = {0, 2, 4};
  private static final int[] HARD = {ACCEPTOR_ID, DONOR_ID, CHARGE_POS_ID};
  private static final int[] SOFT = {264, 263, 391};
  private static final int[][] BINS = {{0, 5, 8}, {5, 0, 6}, {8, 6, 0}};
  private static final int[][] ORDERS = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
  };

  private static void check(String path, boolean ok) {
    checks.merge(path, 1, Integer::sum);
    if (!ok) failed.merge(path, 1, Integer::sum);
  }

  private static byte[] peak(int bin) {
    var h = new byte[80];
    h[bin] = 100;
    return h;
  }

  private static MolDistHistVizHiddenPPPoints source(boolean hard) {
    // O=C(N)C[NH3+]. The sites are the oxygen, amide nitrogen and cation.
    var m = new Molecule3D();
    for (int z : new int[] {8, 6, 7, 6, 7}) m.addAtom(z);
    m.addBond(0, 1, 2);
    m.addBond(1, 2, 1);
    m.addBond(1, 3, 1);
    m.addBond(3, 4, 1);
    m.setAtomCharge(4, 1);
    var g = new MolDistHistViz(3, m);
    if (hard) g.setModeFlexophore(MODE_HARD_PPPOINTS);
    for (int s = 0; s < 3; s++) {
      var p = new PPNodeViz();
      p.add(hard ? HARD[s] : SOFT[s]);
      p.addIndexOriginalAtom(ATOM[s]);
      g.addNode(p);
      for (int j = 0; j < s; j++) g.setDistHist(j, s, peak(BINS[s][j]));
    }
    g.realize();
    return new MolDistHistVizHiddenPPPoints(g);
  }

  private static int site(MolDistHistViz g, int slot) {
    var atoms = g.getNode(slot).getArrayIndexOriginalAtoms();
    if (atoms.length == 1) for (int i = 0; i < 3; i++) if (atoms[0] == ATOM[i]) return i;
    throw new AssertionError("Unrecognized point");
  }

  private static int slot(MolDistHistViz g, int s) {
    for (int i = 0; i < g.getNumPPNodes(); i++) if (site(g, i) == s) return i;
    throw new AssertionError("Missing site " + s);
  }

  private static void reorder(MolDistHistViz g, int[] order) {
    for (int i = 0; i < 3; i++) {
      int old = slot(g, order[i]);
      if (i != old) g.swapNodes(i, old);
    }
  }

  private static void tag(MolDistHistVizHiddenPPPoints g, int mask) {
    g.resetHiddenPharmacophorePoints();
    g.resetInevitablePharmacophorePoints();
    for (int s = 0; s < 3; s++) {
      int i = slot(g, s);
      if ((mask & (1 << s)) == 0) g.addHiddenPharmacophorePoint((byte) i);
      g.setNodeWeight(i, 1.5 + .5 * s);
    }
    g.addMandatoryPharmacophorePoint(slot(g, Integer.numberOfTrailingZeros(mask)));
  }

  private static void selection(boolean hard, int[] order, int mask) {
    var g = source(hard);
    tag(g, mask);
    reorder(g, order);
    int required = Integer.numberOfTrailingZeros(mask);
    for (int i = 0; i < 3; i++) {
      int s = order[i];
      check(
          "hiddenSwap", g.isHiddenPharmacophorePointAbsolute((byte) i) == ((mask & (1 << s)) == 0));
      check("mandatorySwap", g.isMandatoryPharmacophorePoint(i) == (s == required));
      check("weightSwap", g.getWeightPharmacophorePoint(i) == 1.5 + .5 * s);
    }
    // Supply fresh annotations so an incorrect swap cannot mask a faulty copy.
    tag(g, mask);
    var target = source(!hard);
    g.copy(target);
    check("transfer", target.getSizeSkipHidden() == Integer.bitCount(mask));
    check("transferMode", target.isChargePos(slot(target, 2)) == hard);
    for (int i = 0; i < 3; i++)
      check(
          "transferredSite",
          target.isHiddenPharmacophorePointAbsolute((byte) i) == ((mask & (1 << order[i])) == 0));
    var visible = g.getMolDistHistVizSkipHidden();
    int[] slots = new int[Integer.bitCount(mask)];
    int n = 0;
    for (int i = 2; i >= 0; i--) if ((mask & (1 << order[i])) != 0) slots[n++] = i;
    var fragment = getSubFragment(g, slots);
    check("sameSelection", fragment.equals(visible) && visible.equals(fragment));
    int actual = 0;
    for (int i = 0; i < n; i++) {
      int s = site(visible, i);
      actual |= 1 << s;
      check("labels", visible.getNode(i).getInteractionType(0) == (hard ? HARD[s] : SOFT[s]));
      check("parentSlot", order[fragment.getArrIndexParentNodes()[i]] == site(fragment, i));
      check(
          "visibleMode",
          visible.getNode(i).getModeFlexophore()
              == (hard ? MODE_HARD_PPPOINTS : MODE_SOFT_PPPOINTS));
      check(
          "fragmentMode",
          fragment.getNode(i).getModeFlexophore()
              == (hard ? MODE_HARD_PPPOINTS : MODE_SOFT_PPPOINTS));
      check("mandatoryProjection", visible.isMandatoryPharmacophorePoint(i) == (s == required));
      check("weights", visible.getWeightPharmacophorePoint(i) == 1.5 + .5 * s);
      for (int j = 0; j < i; j++) {
        byte[] expected = peak(BINS[s][site(visible, j)]);
        check(
            "edge",
            Arrays.equals(expected, visible.getDistHist(i, j))
                && Arrays.equals(expected, visible.getDistHist(j, i)));
      }
    }
    check(
        "selection",
        actual == mask && visible.getNumPPNodes() == n && fragment.getNumPPNodes() == n);
    var twin = visible.copy();
    twin.setMappingIndex(0, 8);
    twin.getNode(0).setCoordinates(3, 2, 1);
    check("sameKey", visible.equals(twin) && Set.of(visible).contains(twin));
    check(
        "hash",
        visible.hashCode() == twin.hashCode() && new HashSet<>(List.of(visible, twin)).size() == 1);
    if (n > 1) {
      twin.setDistHist(0, 1, peak(17));
      check("differentKey", !visible.equals(twin) && visible.getDistHist(0, 1)[17] == 0);
    }
    if (!hard) compact(visible);
  }

  @SuppressWarnings("deprecation")
  private static void compact(MolDistHistViz g) {
    var c = g.getMolDistHist();
    int n = g.getNumPPNodes();
    var rows = new int[n][1];
    for (int i = 0; i < n; i++) {
      int s = site(g, i);
      rows[i][0] = ATOM[s];
      check("compactLabels", c.getNode(i).getInteractionType(0) == SOFT[s]);
      check("afterProjection", g.getWeightPharmacophorePoint(i) == 1.5 + .5 * s);
    }
    c.setNodeAtoms(rows);
    var copy = c.copy();
    check("copyIdentity", c.equals(copy) && c.hashCode() == copy.hashCode());
    check("rows", Arrays.deepEquals(rows, copy.getNodeAtoms()));
    if (copy.getNodeAtoms() != null) {
      copy.getNodeAtoms()[0][0] = 77;
      check("ownRows", c.getNodeAtoms()[0][0] == ATOM[site(g, 0)] && c.equals(copy));
    }
    if (n > 1) {
      var mismatch = new MolDistHist(n);
      for (int i = 0; i < n; i++)
        mismatch.addNode(PPNode.read("" + (i == n - 1 ? 390 : SOFT[site(g, i)])));
      mismatch.realize();
      try {
        MolDistHistViz.merge(g, mismatch);
        throw new AssertionError("mismatch accepted");
      } catch (ArrayIndexOutOfBoundsException e) {
        check("diagnostic", false);
      } catch (RuntimeException e) {
        check("diagnostic", e.getMessage().startsWith("Node " + (n - 1) + " differs."));
      }
      check("unchanged", Arrays.equals(g.getDistHist(0, 1), peak(BINS[site(g, 0)][site(g, 1)])));
    }
  }

  private static void weights(boolean hard, int[] order) {
    for (int high = 0; high < 3; high++)
      for (int low = 0; low < 3; low++)
        if (high != low) {
          var g = source(hard);
          reorder(g, order);
          int[] labels = {1, 1, 1, 1, 1};
          labels[ATOM[high]] = 2;
          labels[ATOM[low]] = 0;
          int external = 3 - high - low;
          g.setNodeWeight(slot(g, external), 2.5);
          MolDistHistVizHelper.setWeightsFromCategory(g, labels);
          check(
              "currentSlots",
              g.isMandatoryPharmacophorePoint(slot(g, high))
                  && g.getWeightPharmacophorePoint(slot(g, high)) == 2
                  && g.getWeightPharmacophorePoint(slot(g, low)) == .5);
          check("external", g.getWeightPharmacophorePoint(slot(g, external)) == 2.5);
          g.canonize();
          g.canonize();
          check(
              "retained",
              g.isMandatoryPharmacophorePoint(slot(g, high))
                  && g.getWeightPharmacophorePoint(slot(g, high)) == 2);
        }
  }

  public static void main(String[] args) {
    if (args.length > 1 || (args.length == 1 && !args[0].equals("observe")))
      throw new IllegalArgumentException("[observe]");
    for (boolean hard : new boolean[] {true, false})
      for (var order : ORDERS) {
        for (int mask = 1; mask < 8; mask++) selection(hard, order, mask);
        weights(hard, order);
      }
    checks.forEach(
        (key, count) -> System.out.printf("%s %d %d%n", key, count, failed.getOrDefault(key, 0)));
    if (args.length == 0 && !failed.isEmpty()) throw new AssertionError(failed);
  }
}
