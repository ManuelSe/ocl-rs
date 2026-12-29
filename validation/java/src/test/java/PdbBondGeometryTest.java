import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbBondGeometryTest {
  // Distances in angstroms. Rotate the pair into the x-z plane and translate it.
  private static Molecule3D pair(double r) {
    var m = new Molecule3D();
    for (int i = 0; i < 2; i++) {
      int a = m.addAtom(6);
      m.setAtomX(a, 2 + 0.6 * r * i);
      m.setAtomY(a, 4);
      m.setAtomZ(a, -1 + 0.8 * r * i);
    }
    return m;
  }

  @Test
  @SuppressWarnings("deprecation")
  void distanceAndOrder() throws Exception {
    for (double r : new double[] {1.54, 1.34, 3.6}) {
      var supplied = pair(r);
      BondsCalculator.createBonds(supplied, false, null);
      assertEquals(r > 3 ? 0 : 1, supplied.getAllBonds());
      var automatic = pair(r);
      new BondOrderCalculator(automatic).calculateBondOrders();
      assertEquals(supplied.getAllBonds(), automatic.getAllBonds());
      if (r > 3) continue;
      int expected = r < 1.4 ? 2 : 1;
      assertEquals(expected, automatic.getBondOrder(0));
      BondsCalculator.calculateBondOrders(supplied, false);
      // Legacy two-terminal-atom heuristic. Record its departure from the short-pair expectation.
      assertEquals(1, supplied.getBondOrder(0));
      assertEquals(r < 1.4, supplied.getBondOrder(0) != expected);
    }
  }

  @Test
  @SuppressWarnings("unchecked")
  void aromaticRingMask() {
    for (boolean explicit : new boolean[] {false, true})
      for (boolean whole : new boolean[] {false, true}) {
        var m = new SmilesParser().parseMolecule("C1CCCCC1");
        m.ensureHelperArrays(Molecule.cHelperRings);
        Set<Integer> atoms = Set.of(0, 1, 2, 3, 4, 5);
        Set<Integer> bonds = whole ? atoms : Set.of(0, 1, 2, 3, 4);
        if (explicit) {
          var rings = m.getRingSetSimple();
          assertEquals(1, rings.getSize());
          ArrayList<Integer>[] membership = (ArrayList<Integer>[]) new ArrayList<?>[6];
          for (int i = 0; i < 6; i++) membership[i] = new ArrayList<>(List.of(0));
          assertTrue(BondsCalculator.aromatize(m, membership, rings, atoms, bonds));
        } else assertTrue(BondsCalculator.aromatize(m, atoms, bonds));
        m.ensureHelperArrays(Molecule.cHelperRings);
        for (int i = 0; i < 6; i++) {
          assertEquals(whole, m.isAromaticAtom(i));
          assertEquals(whole ? 1 : 0, m.getAtomPi(i));
        }
      }
  }

  // Each C-N candidate has the same substitution count so all reference
  // single-bond lengths cancel. Only N0 can have a phenyl neighbour.
  private static void guanidine(int kind, int[] order, double delta, boolean infer, boolean rotate)
      throws Exception {
    var m = new Molecule3D();
    int center = m.addAtom(6);
    int[] nitrogen = new int[3];
    double[] radius = {1.33 + delta, 1.33, 1.37};
    List<int[]> bonds = new ArrayList<>();
    for (int i : order) {
      int n = nitrogen[i] = m.addAtom(7);
      double t = i * 2 * Math.PI / 3;
      double x = radius[i] * Math.cos(t), y = radius[i] * Math.sin(t);
      m.getAtomCoordinates(n).set(x, y, 0);
      bonds.add(new int[] {center, n});
      if (kind == 0) continue;
      // Attach a methyl or put the ipso carbon 1.41 angstroms along the same ray.
      boolean phenyl = kind == 2 && i == 0;
      double u = t + Math.PI / 3;
      for (int k = 0; k < (phenyl ? 6 : 1); k++) {
        int a = m.addAtom(6);
        double angle = u + k * Math.PI / 3;
        double offset = phenyl ? 2.8 : 2.86;
        m.getAtomCoordinates(a)
            .set(
                x + offset * Math.cos(u) - 1.39 * Math.cos(angle),
                y + offset * Math.sin(u) - 1.39 * Math.sin(angle),
                0);
        bonds.add(new int[] {a - 1, a});
        if (k == 5) bonds.add(new int[] {a, n + 1});
      }
    }
    if (rotate)
      for (int i = 0; i < m.getAllAtoms(); i++) {
        var c = m.getAtomCoordinates(i);
        c.set(3 - c.y, 2, 7 - c.x);
      }
    if (!infer) for (var pair : bonds) m.addBond(pair[0], pair[1], Molecule.cBondTypeSingle);
    new BondOrderCalculator(m).calculateBondOrders();
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(bonds.size(), m.getAllBonds());
    for (var pair : bonds) assertTrue(m.getBond(pair[0], pair[1]) >= 0);
    // The aromatic neighbour permits an extra 0.01 angstrom deviation.
    int preferred = delta < (kind == 2 ? .01 : 0) ? 0 : 1;
    for (int i = 0; i < 3; i++)
      assertEquals(i == preferred ? 2 : 1, m.getBondOrder(m.getBond(center, nitrogen[i])));
    int hydrogens = 0, aromatic = 0, doubles = 0;
    for (int i = 0; i < m.getAllAtoms(); i++) {
      assertEquals(0, m.getAtomCharge(i));
      if (m.isAromaticAtom(i)) aromatic++;
      hydrogens += m.getImplicitHydrogens(i);
    }
    for (int b = 0; b < m.getAllBonds(); b++) if (m.getBondOrder(b) == 2) doubles++;
    assertEquals(kind == 2 ? 6 : 0, aromatic);
    assertEquals(kind == 2 ? 4 : 1, doubles);
    assertEquals(new int[] {5, 11, 13}[kind], hydrogens);
  }

  @Test
  void guanidinePreference() throws Exception {
    for (int kind : new int[] {0, 1, 2})
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          if (i != j)
            for (double delta : new double[] {-.025, -.005, .005, .015, .025})
              for (boolean infer : new boolean[] {true, false})
                for (boolean rotate : new boolean[] {true, false})
                  guanidine(kind, new int[] {i, j, 3 - i - j}, delta, infer, rotate);
  }

  @Test
  void amidinePlacement() throws Exception {
    // Planar HN=CH-NH2 heavy skeleton. Either nitrogen may be the short contact.
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        if (i != j)
          for (boolean infer : new boolean[] {true, false})
            for (boolean swap : new boolean[] {true, false})
              for (int degrees : new int[] {115, 120, 125}) {
                int[] role = {i, j, 3 - i - j};
                var m = new Molecule3D();
                int[] atom = new int[3];
                for (int index : role) atom[index] = m.addAtom(index == 1 ? 6 : 7);
                double t = Math.toRadians(degrees);
                double first = swap ? 1.37 : 1.29, second = swap ? 1.29 : 1.37;
                m.getAtomCoordinates(atom[0]).set(first, 0, 0);
                m.getAtomCoordinates(atom[2]).set(second * Math.cos(t), 0, second * Math.sin(t));
                if (!infer) {
                  m.addBond(atom[0], atom[1], 1);
                  m.addBond(atom[1], atom[2], 1);
                }
                new BondOrderCalculator(m).calculateBondOrders();
                m.ensureHelperArrays(Molecule.cHelperNeighbours);
                assertEquals(2, m.getBonds());
                assertEquals(swap ? 1 : 2, m.getBondOrder(m.getBond(atom[0], atom[1])));
                assertEquals(swap ? 2 : 1, m.getBondOrder(m.getBond(atom[1], atom[2])));
                assertEquals(1, m.getImplicitHydrogens(atom[1]));
                for (int a : atom) assertEquals(0, m.getAtomCharge(a));
                assertEquals(3, m.getImplicitHydrogens(atom[0]) + m.getImplicitHydrogens(atom[2]));
              }
  }

  // The remaining ring carbons must have a perfect matching once both
  // carbonyls have been assigned. Meta substitution cannot satisfy this.
  @Test
  void quinonePaths() throws Exception {
    checkRing(1.42);
    checkRing(1.39);
  }

  private static void checkRing(double radiusCC) throws Exception {
    for (int site : new int[] {1, 2, 3})
      for (boolean shortBond : new boolean[] {true, false})
        for (int start = 0; start < 6; start++)
          for (int step : new int[] {1, -1})
            for (boolean infer : new boolean[] {true, false})
              for (boolean tilt : new boolean[] {true, false}) {
                var m = new Molecule3D();
                int[] atoms = new int[8];
                for (int i = 0; i < 8; i++) {
                  int role = i < 6 ? Math.floorMod(start + i * step, 6) : i;
                  int atom = atoms[role] = m.addAtom(role < 6 ? 6 : 8);
                  double t = (role < 6 ? role : (role - 6) * site) * Math.PI / 3;
                  double radius = radiusCC + (role < 6 ? 0 : shortBond ? 1.20 : 1.37);
                  double x = radius * Math.cos(t), y = radius * Math.sin(t);
                  if (tilt) m.getAtomCoordinates(atom).set(5 + y, 2, -3 + x);
                  else m.getAtomCoordinates(atom).set(x, y, 0);
                }
                if (!infer) {
                  for (int i = 0; i < 6; i++) m.addBond(atoms[i], atoms[(i + 1) % 6], 1);
                  m.addBond(atoms[0], atoms[6], 1);
                  m.addBond(atoms[site], atoms[7], 1);
                }
                new BondOrderCalculator(m).calculateBondOrders();
                m.ensureHelperArrays(Molecule.cHelperRings);
                assertEquals(8, m.getBonds());
                boolean oxidized = shortBond && site != 2;
                // Characterize the unresolved order effect separately. On the
                // shorter regular ortho ring the initial matching determines
                // whether the two short C-O bonds become carbonyls.
                if (shortBond && site == 1 && radiusCC == 1.39)
                  oxidized = (start % 2 == 0) == (step == 1);
                for (int i = 0; i < 2; i++) {
                  int bond = m.getBond(atoms[i * site], atoms[6 + i]);
                  assertEquals(oxidized ? 2 : 1, m.getBondOrder(bond));
                  assertEquals(oxidized ? 0 : 1, m.getImplicitHydrogens(atoms[6 + i]));
                }
                for (int i = 0; i < 6; i++) {
                  int bond = m.getBond(atoms[i], atoms[(i + 1) % 6]);
                  assertEquals(!oxidized, m.isAromaticBond(bond));
                  if (oxidized) {
                    boolean paired = i == 4 || i == (site == 1 ? 2 : 1);
                    assertEquals(paired ? 2 : 1, m.getBondOrder(bond));
                  }
                  assertEquals(i == 0 || i == site ? 0 : 1, m.getImplicitHydrogens(atoms[i]));
                }
                for (int atom : atoms) assertEquals(0, m.getAtomCharge(atom));
              }
  }
}
