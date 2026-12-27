import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.util.ArrayList;
import org.junit.jupiter.api.Test;

class HydrogenAxisRemovalTest {
  private static final boolean PIN = true;

  private static int[] order(int n, int rank) {
    var v = new ArrayList<Integer>();
    for (int i = 0; i < n; i++) v.add(i);
    int[] a = new int[n];
    for (int i = 0; i < n; i++) {
      a[i] = v.remove(rank % (n - i));
      rank /= n - i;
    }
    return a;
  }

  private static final int[] REF = {35, 8, 42, 19, 71, 10}, MAP = {4, 17, 89, 21, 59, 29};
  private static final String[] ATOM = {
    "C -1 0", "C 0 0", "C 1 0", "F -1.5 1", "Cl 1.5 -1", "H -1.5 -1"
  };
  private static final int[][] EDGES = {{0, 1}, {1, 2}, {0, 3}, {2, 4}, {0, 5}};

  private static String table(int rank, int cfg, int mass, boolean heavy) {
    var s = new StringBuilder("M  V30 BEGIN CTAB\nM  V30 COUNTS 6 5 0 0 1\nM  V30 BEGIN ATOM\n");
    for (int i : order(6, rank)) {
      s.append(
          "M  V30 "
              + REF[i]
              + " "
              + ATOM[i]
              + " 0 "
              + MAP[i]
              + (i == 5 && mass != 0 ? " MASS=" + mass : "")
              + "\n");
    }
    s.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (int k : order(5, rank % 120)) {
      s.append(
          "M  V30 "
              + (70 - k * 3)
              + " "
              + (k < 2 ? 2 : 1)
              + " "
              + REF[EDGES[k][0]]
              + " "
              + REF[EDGES[k][1]]);
      if (k == (heavy ? 2 : 4)) s.append(" CFG=" + (heavy ? 4 - cfg : cfg));
      s.append("\n");
    }
    return s
        + "M  V30 END BOND\n"
        + "M  V30 BEGIN COLLECTION\n"
        + "M  V30 MDLV30/STEABS ATOMS=(1 8)\n"
        + "M  V30 END COLLECTION\n"
        + "M  V30 END CTAB\n";
  }

  private static String rxn(int rank, int cfg, int mass, boolean heavy) {
    return "$RXN V3000\naxis\n\n\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n"
        + table(rank, cfg, mass, heavy)
        + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n"
        + table(719 - rank, 4 - cfg, mass, heavy)
        + "M  V30 END PRODUCT\nM  END\n";
  }

  private static int index(StereoMolecule m, int map) {
    for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomMapNo(i) == map) return i;
    return -1;
  }

  private static StereoMolecule axis(int type) {
    var m = new StereoMolecule();
    double[][] coords = {{-1, 0}, {0, 0}, {1, 0}, {-1.5, -1}, {1.5, 1}, {-1.5, 1}};
    for (int i = 0; i < 6; i++) {
      int a = m.addAtom(coords[i][0], coords[i][1]);
      m.setAtomicNo(a, new int[] {6, 6, 6, 9, 17, 1}[i]);
      m.setAtomMapNo(a, i + 1, false);
    }
    m.addBond(0, 1, 2);
    m.addBond(1, 2, 2);
    m.addBond(0, 3, 1);
    m.addBond(2, 4, 1);
    m.addBond(0, 5, type);
    return m;
  }

  private static StereoMolecule incoming(
      int mask, boolean leftUp, boolean rightUp, boolean axisUp) {
    var m = axis(axisUp ? cBondTypeUp : cBondTypeDown);
    for (int side = 0; side < 2; side++)
      if ((mask & (1 << side)) != 0) {
        int neighbor = 3 + side, end = 2 * side;
        m.setAtomicNo(neighbor, 6);
        int sign = side == 0 ? -1 : 1;
        int hal = m.addAtom(sign * 2.5, (double) sign);
        m.setAtomicNo(hal, 35);
        int second = m.addAtom((double) sign, sign * 2.0);
        m.setAtomicNo(second, side == 0 ? 17 : 9);
        m.addBond(neighbor, hal, 1);
        m.addBond(neighbor, second, 1);
        int edge = 2 + side;
        m.setBondAtom(0, edge, neighbor);
        m.setBondAtom(1, edge, end);
        m.setBondType(edge, (side == 0 ? leftUp : rightUp) ? cBondTypeUp : cBondTypeDown);
      }
    return m;
  }

  private static Reaction parse(String text, boolean tables) throws Exception {
    var r = new Reaction();
    assertTrue(new RXNFileParser().parse(r, text, tables));
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    return r;
  }

  private static void verify(StereoMolecule m, int cfg, int mass, boolean explicit, boolean lost)
      throws Exception {
    m.ensureHelperArrays(cHelperCIP);
    int count = explicit ? 6 : 5;
    assertEquals(count, m.getAllAtoms());
    assertEquals(count - 1, m.getAllBonds());
    assertEquals(mass == 0 ? 5 : 6, m.getAtoms());
    int[] a = new int[6];
    int[] atomicNumbers = {6, 6, 6, 9, 17, 1};
    for (int i = 0; i < count; i++) {
      a[i] = index(m, MAP[i]);
      assertTrue(a[i] >= 0);
      assertEquals(atomicNumbers[i], m.getAtomicNo(a[i]));
      assertEquals(i == 5 ? mass : 0, m.getAtomMass(a[i]));
      assertEquals(0, m.getAtomCharge(a[i]));
    }
    if (!explicit) assertEquals(-1, index(m, MAP[5]));
    for (int i = 0; i < count - 1; i++) {
      int b = m.getBond(a[EDGES[i][0]], a[EDGES[i][1]]);
      assertTrue(b >= 0);
      assertEquals(i < 2 ? 2 : 1, m.getBondOrder(b));
    }
    assertEquals(1, m.getAllHydrogens(a[0]));
    assertEquals(1, m.getAllHydrogens(a[2]));
    assertEquals(explicit ? 0 : 1, m.getImplicitHydrogens(a[0]));
    int center = a[1];
    assertEquals(center, m.findAlleneCenterAtom(a[0]));
    assertEquals(cESRTypeAbs, m.getAtomESRType(center));
    if (lost) {
      assertEquals(-1, m.getStereoBond(center));
      assertEquals(cAtomParityUnknown, m.getAtomParity(center));
      assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(center));
      assertTrue(m.getStereoProblem(center));
      assertThrows(Exception.class, m::validate);
    } else {
      m.validate();
      assertTrue(m.getStereoBond(center) >= 0);
      // A solid H wedge places the higher-priority F behind the plane.
      // Looking along the axis, the high ligands F to Cl give a clockwise turn.
      assertEquals(cfg == 1 ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(center));
    }
  }

  @Test
  void terminalWedge() throws Exception {
    // Six-atom and five-bond permutations are paired, not a Cartesian product.
    // Each side starts cold, or at one of five deliberately different helper levels.
    int[] levels = {
      cHelperNone,
      cHelperNeighbours,
      cHelperRings,
      cHelperParities,
      cHelperCIP,
      cHelperSymmetrySimple
    };
    for (int rank = 0; rank < 720; rank++) {
      var r = parse(rxn(rank, 1, 0, false), true);
      for (int side = 0; side < 2; side++) {
        var m = r.getMolecule(side);
        int cfg = side == 0 ? 1 : 3;
        var original = new StereoMolecule(m);
        verify(original, cfg, 0, true, false);
        int level = levels[(rank + side) % 6];
        if (level != cHelperNone) m.ensureHelperArrays(level);
        m.removeExplicitHydrogens(true);
        verify(m, cfg, 0, false, PIN);
        assertEquals(!PIN, original.getIDCode().equals(m.getIDCode()));
      }
      assertEquals(PIN, r.getReactant(0).getIDCode().equals(r.getProduct(0).getIDCode()));
    }
  }

  @Test
  void rxnPaths() throws Exception {
    for (int mass : new int[] {0, 1, 2, 3})
      for (boolean heavy : new boolean[] {true, false})
        for (int cfg : new int[] {1, 3}) {
          var r = parse(rxn(43, cfg, mass, heavy), true);
          for (String record :
              new String[] {
                new RXNFileCreator(r).getRXNfile(), new RXNFileV3Creator(r).getRXNfile()
              }) {
            for (boolean tables : new boolean[] {false, true}) {
              var decoded = parse(record, tables);
              for (int side = 0; side < 2; side++) {
                var m = decoded.getMolecule(side);
                verify(r.getMolecule(side), side == 0 ? cfg : 4 - cfg, mass, true, false);
                verify(m, side == 0 ? cfg : 4 - cfg, mass, tables || mass != 0, false);
                assertEquals(r.getMolecule(side).getIDCode(), m.getIDCode());
              }
            }
          }
        }
  }

  @Test
  void controls() throws Exception {
    for (int mass : new int[] {0, 1, 2, 3})
      for (boolean heavy : new boolean[] {true, false}) {
        if (!heavy && mass == 0) continue;
        var r = parse(rxn(603, 3, mass, heavy), true);
        for (int side = 0; side < 2; side++) {
          var m = r.getMolecule(side);
          int cfg = side == 0 ? 3 : 1;
          verify(m, cfg, mass, true, false);
          String id = m.getIDCode();
          m.removeExplicitHydrogens(true);
          verify(m, cfg, mass, mass != 0, false);
          assertEquals(id, m.getIDCode());
        }
      }
  }

  @Test
  void noAssignedHand() throws Exception {
    for (int state = 0; state < 3; state++) {
      var m = axis(cBondTypeUp);
      if (state == 0) m.setBondType(4, cBondTypeSingle);
      if (state == 1) {
        // The pointed end at H cannot specify the allene.
        m.setBondAtom(0, 4, 5);
        m.setBondAtom(1, 4, 0);
      }
      m.ensureHelperArrays(cHelperCIP);
      if (state < 2) assertEquals(cAtomParityUnknown, m.getAtomParity(1));
      else m.validate();
      // State 2 explicitly opts out of 2D stereo repair.
      m.removeExplicitHydrogens(state != 2);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(cAtomParityUnknown, m.getAtomParity(1));
      assertEquals(-1, m.getStereoBond(1));
    }
  }

  private static void adjacent(int mask, boolean lost) throws Exception {
    for (int variant = 0; variant < 8; variant++) {
      var m = incoming(mask, (variant & 1) == 0, (variant & 2) == 0, (variant & 4) == 0);
      m.validate();
      int hand = m.getAtomCIPParity(1);
      String id = m.getIDCode();
      var saved = new StereoMolecule(m);
      saved.ensureHelperArrays(cHelperCIP);
      m.removeExplicitHydrogens(true);
      m.ensureHelperArrays(cHelperCIP);
      for (int side = 0; side < 2; side++)
        if ((mask & (1 << side)) != 0) {
          int n = 3 + side;
          assertEquals(saved.getAtomCIPParity(n), m.getAtomCIPParity(n));
          assertTrue(m.isStereoBond(m.getBond(n, side * 2), n));
        }
      assertEquals(lost ? cAtomCIPParityNone : hand, m.getAtomCIPParity(1));
      assertEquals(!lost, id.equals(m.getIDCode()));
      if (!lost) m.validate();
    }
  }

  @Test
  void freeOppositeEnd() throws Exception {
    adjacent(1, PIN);
    adjacent(2, PIN);
  }

  @Test
  void noSpareBond() throws Exception {
    // Neither incoming wedge belongs to this axis. Preserving both takes precedence
    // over encoding the lost axis by moving an unrelated stereocentre's wedge.
    adjacent(3, true);
  }
}
