import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Development probe for sequential ligand selection and search. */
public class SelectionContacts {
  static final int[] ATOMS = {7, 6, 6, 6, 6, 6, 6, 8, 6, 1, 1};
  static int n;
  static boolean triple;
  static boolean clearOverflow;
  static Map<String, Integer> bad = new TreeMap<>();

  static Molecule3D input(int h, int k, boolean receptorFirst, double r) {
    int[] heavy =
        receptorFirst
            ? new int[] {7, 8, 0, 1, 2, 3, 4, 5, 6}
            : new int[] {0, 1, 2, 3, 4, 5, 6, 7, 8};
    int[] pos = new int[11];
    Molecule3D m = new Molecule3D();
    for (int a = 0, j = 0; a < 11; a++) {
      int site = a == h ? 9 : a == k ? 10 : heavy[j++];
      pos[site] = m.addAtom(ATOMS[site]);
      m.setAtomMapNo(a, site + 1, false);
      m.setAtomName(a, "A" + site);
      m.setPartialCharge(a, site / 16.);
      m.setAtomFlags(a, site == 9 ? LIGAND : site == 10 ? RIGID : IMPORTANT);
      m.setCoordinates(
          a,
          switch (site) {
            case 7 -> new Coordinates(0, 0, 0);
            case 8 -> new Coordinates(-0.6, -0.6 * Math.sqrt(3), 0);
            case 9 -> new Coordinates(r + 9.6, 0, 0);
            case 10 -> new Coordinates(-1.6, -0.6 * Math.sqrt(3), 0);
            default -> new Coordinates(r + 1.4 * site, 0, 0);
          });
    }
    for (int j = 0; j < 6; j++)
      m.addBond(
          pos[j],
          pos[j + 1],
          j == 3 ? (triple ? cBondTypeTriple : cBondTypeDouble) : cBondTypeSingle);
    m.addBond(pos[7], pos[8], cBondTypeDouble);
    m.addBond(pos[6], pos[9], cBondTypeSingle);
    m.addBond(pos[8], pos[10], cBondTypeSingle);
    return m;
  }

  static int[] order(Molecule3D m) {
    int[] a = new int[m.getAllAtoms()];
    for (int i = 0; i < a.length; i++) a[i] = m.getAtomMapNo(i) - 1;
    return a;
  }

  static void check(boolean ok, String stage) {
    if (!ok) bad.merge(stage, 1, Integer::sum);
  }

  static boolean same(Molecule3D m, int... sites) {
    int[] ids = order(m);
    Arrays.sort(ids);
    if (!Arrays.equals(ids, sites)) return false;
    for (int a = 0; a < ids.length; a++) {
      int i = m.getAtomMapNo(a) - 1;
      int flags = i == 9 ? LIGAND : i == 10 ? RIGID : IMPORTANT | (i < 7 ? LIGAND : RIGID);
      if (m.getAtomicNo(a) != ATOMS[i]
          || m.getAtomFlags(a) != flags
          || !("A" + i).equals(m.getAtomName(a))
          || m.getPartialCharge(a) != i / 16.) return false;
    }
    return true;
  }

  static boolean ligand(Molecule3D m, boolean withH) {
    if (m == null || !(withH ? same(m, 0, 1, 2, 3, 4, 5, 6, 9) : same(m, 0, 1, 2, 3, 4, 5, 6)))
      return false;
    int[] ids = order(m);
    Set<String> bonds = new TreeSet<>();
    for (int b = 0; b < m.getAllBonds(); b++) {
      int i = ids[m.getBondAtom(0, b)], j = ids[m.getBondAtom(1, b)];
      bonds.add(Math.min(i, j) + "-" + Math.max(i, j) + ":" + m.getBondOrder(b));
    }
    var expected =
        new TreeSet<>(
            Set.of("0-1:1", "1-2:1", "2-3:1", triple ? "3-4:3" : "3-4:2", "4-5:1", "5-6:1"));
    if (withH) expected.add("6-9:1");
    return bonds.equals(expected) && m.getAllBonds() == expected.size();
  }

  static void search(Molecule3D m, boolean contact, boolean first, boolean near) {
    int[] before = order(m);
    List<int[]> pairs;
    if (contact) pairs = getHBonds(m);
    else {
      Molecule3D q = new Molecule3D();
      q.addAtom(7);
      q.addAtom(6);
      q.addBond(0, 1, cBondTypeSingle);
      q.ensureHelperArrays(cHelperNeighbours);
      pairs = getFragmentMatches(q, m);
    }
    String name = (contact ? "contact" : "match") + (first ? "First" : "Second");
    check(Arrays.equals(before, order(m)), name + "Order");
    int[] ids = order(m);
    check(
        contact && !near
            ? pairs.isEmpty()
            : pairs.size() == 1
                && ids[pairs.get(0)[0]] == 0
                && ids[pairs.get(0)[1]] == (contact ? 7 : 1),
        name + "Sites");
  }

  static void run(
      int h, int k, boolean receptorFirst, int helper, boolean contactsFirst, boolean near) {
    n++;
    Molecule3D m = input(h, k, receptorFirst, near ? 3.2 : 4.0);
    if (helper != 0) m.ensureHelperArrays(helper);
    int[] original = order(m);
    markLigands(m);
    check(Arrays.equals(original, order(m)) && same(m, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10), "mark");
    makeProteinRigid(m);
    check(same(m, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9), "rigid");
    m.ensureHelperArrays(cHelperNeighbours);
    search(m, contactsFirst, true, near);
    m.ensureHelperArrays(cHelperNeighbours);
    search(m, !contactsFirst, false, near);
    m.ensureHelperArrays(cHelperNeighbours);
    int[] before = order(m);
    check(ligand(extractLigand(m), true), "extractLigand");
    check(Arrays.equals(before, order(m)), "ligandOrder");
    m.ensureHelperArrays(cHelperNeighbours);
    var fragments = extractFragments(m);
    check(
        fragments != null && fragments.size() == 1 && ligand(fragments.get(0), false),
        "extractFragments");
    m.ensureHelperArrays(cHelperNeighbours);
    if (!clearOverflow)
      try {
        var ligands = extractLigands(m);
        check(ligands.size() == 1 && ligand(ligands.get(0), false), "extractLigands");
      } catch (StackOverflowError e) {
        if (Arrays.stream(e.getStackTrace())
            .noneMatch(
                t ->
                    t.getClassName().equals(Molecule3D.class.getName())
                        && t.getMethodName().equals("clear"))) throw e;
        clearOverflow = true;
        check(false, "clearOverflow");
      }
    check(same(m, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9), "retained");
  }

  public static void main(String[] args) {
    var options = List.of(args);
    triple = options.contains("triple");
    for (int h = 0; h < 11; h++)
      for (int k = 0; k < 11; k++)
        if (h != k)
          for (boolean receptorFirst : new boolean[] {false, true})
            for (int helper : new int[] {0, cHelperNeighbours, cHelperCIP})
              for (boolean first : new boolean[] {false, true})
                for (boolean near : new boolean[] {false, true})
                  run(h, k, receptorFirst, helper, first, near);
    System.out.println(n + " " + bad);
    if (!options.contains("observe") && !bad.isEmpty()) throw new AssertionError();
  }
}
