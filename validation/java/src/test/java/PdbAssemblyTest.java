import static com.actelion.research.chem.interactions.statistics.WaterInteractionHelper.*;
import static com.actelion.research.chem.io.pdb.parser.StructureAssembler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.HydrogenAssembler;
import com.actelion.research.chem.io.pdb.parser.*;
import com.actelion.research.util.IntArrayComparator;
import com.actelion.research.util.SortedList;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbAssemblyTest {
  private static final boolean PIN = true;

  private static String line(
      boolean het,
      int id,
      String name,
      String res,
      int seq,
      double x,
      double y,
      double z,
      String element) {
    String result =
        String.format(
            Locale.ROOT,
            "%-6s%5d %4s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ",
            het ? "HETATM" : "ATOM",
            id,
            name,
            res,
            seq,
            x,
            -y,
            -z,
            1.,
            15.,
            element);
    assertEquals(80, result.length());
    return result + "\n";
  }

  // An unrelated ATOM keeps the pre-pdb-004 pin on the same assembly path.
  private static String anchor() {
    return line(false, 1, " C1 ", "UNK", 1, -20, 0, 0, "C");
  }

  private static String het(int id, String e, String name, double x, double y, double z) {
    return line(true, id, e, name, id, x, y, z, e);
  }

  private static String link(int i, int j) {
    return String.format(Locale.ROOT, "CONECT%5d%5d\nCONECT%5d%5d\n", i, j, j, i);
  }

  private static PDBFileEntry read(String s) throws Exception {
    return new PDBFileParser().parse(new BufferedReader(new StringReader(s + "END\n")));
  }

  private static Molecule3D one(Map<String, List<Molecule3D>> groups, String kind) {
    assertEquals(1, groups.get(kind).size(), kind);
    var m = groups.get(kind).get(0);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  private static int atom(Molecule3D m, int serial) {
    int found = -1;
    for (int i = 0; i < m.getAllAtoms(); i++)
      if (m.getAtomSequence(i) == serial) {
        assertEquals(-1, found);
        found = i;
      }
    assertTrue(found >= 0, "missing serial " + serial);
    return found;
  }

  private static int bond(Molecule3D m, int a, int b) {
    int u = atom(m, a), v = atom(m, b);
    for (int i = 0; i < m.getAllBonds(); i++)
      if ((m.getBondAtom(0, i) == u && m.getBondAtom(1, i) == v)
          || (m.getBondAtom(0, i) == v && m.getBondAtom(1, i) == u)) return i;
    return -1;
  }

  private static String amine() {
    return line(false, 1, " C  ", "UNK", 1, -1.47, 0, 0, "C")
        + line(false, 2, " N  ", "UNK", 1, 0, 0, 0, "N");
  }

  private static Molecule3D coordinated(double y, double z, int charge) throws Exception {
    var m = one(read(amine() + het(3, "ZN", "ZN", .701, y, z)).extractMols(), PROTEIN_GROUP);
    assertEquals(3, m.getAllAtoms());
    assertEquals(2, m.getAllBonds());
    assertEquals(1, m.getBondOrder(bond(m, 1, 2)));
    assertEquals(Molecule.cBondTypeMetalLigand, m.getBondType(bond(m, 2, 3)));
    int n = atom(m, 2);
    assertEquals(charge, m.getAtomCharge(n));
    assertEquals(2 + charge, m.getImplicitHydrogens(n));
    assertEquals(3, m.getImplicitHydrogens(atom(m, 1)));
    return m;
  }

  @Test
  void secondPosition() throws Exception {
    // The second ideal H is rotated by 120 degrees around C-N.
    var m = coordinated(1.714, -.990, PIN ? 0 : -1);
    int n = atom(m, 2);
    var h = new HydrogenAssembler(m).getImplicitHydrogenPositions(n);
    var metal = m.getAtomCoordinates(atom(m, 3));
    assertEquals(PIN ? 2 : 1, h.size());
    assertTrue(h.get(0).getAngle(metal) > Math.PI / 5);
    if (PIN) assertTrue(h.get(1).getAngle(metal) < 0.001);
  }

  @Test
  void coordinationControls() throws Exception {
    coordinated(0, 1.980, -1);
    coordinated(-1.714, -.990, 0);
    var m = one(read(amine()).extractMols(), PROTEIN_GROUP);
    assertEquals(2, m.getImplicitHydrogens(atom(m, 2)));
    assertEquals(0, m.getAtomCharge(atom(m, 2)));
    var group = read(amine() + het(3, "ZN", "ZN", 7, 0, 0)).extractMols();
    assertEquals(2, one(group, PROTEIN_GROUP).getAllAtoms());
    assertEquals(30, one(group, LIGAND_GROUP).getAtomicNo(0));
  }

  private static String zinc(int metal, boolean water, double distance, boolean explicit) {
    int oxygen = 5 - metal;
    String z = het(metal, "ZN", "ZN", 0, 0, 0);
    String o = het(oxygen, "O", water ? "HOH" : "LIG", distance, 0, 0);
    return anchor() + (metal == 2 ? z + o : o + z) + (explicit ? link(2, 3) : "");
  }

  private static void complex(Map<String, List<Molecule3D>> group, int metal) {
    var m = one(group, LIGAND_GROUP);
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(30, m.getAtomicNo(atom(m, metal)));
    assertEquals(8, m.getAtomicNo(atom(m, 5 - metal)));
    assertEquals(Molecule.cBondTypeMetalLigand, m.getBondType(bond(m, 2, 3)));
    assertEquals(0, m.getBondOrder(0));
    assertTrue(group.get(SOLVENT_GROUP).isEmpty());
    assertFalse(m.isCovalentLigand());
  }

  @Test
  void metalSerial() throws Exception {
    for (boolean explicit : new boolean[] {false, true})
      for (boolean detach : new boolean[] {false, true}) {
        var group = read(zinc(3, false, 2.1, explicit)).extractMols(detach, false);
        if (PIN) {
          assertEquals(2, group.get(LIGAND_GROUP).size());
          for (var m : group.get(LIGAND_GROUP)) {
            assertEquals(1, m.getAllAtoms());
            assertEquals(0, m.getAllBonds());
          }
        } else complex(group, 3);
      }
  }

  @Test
  void metalControls() throws Exception {
    for (boolean explicit : new boolean[] {false, true})
      complex(read(zinc(2, false, 2.1, explicit)).extractMols(), 2);
    for (int metal : new int[] {2, 3})
      assertEquals(2, read(zinc(metal, false, 6, false)).extractMols().get(LIGAND_GROUP).size());
    var direct = read(zinc(2, false, 2.1, false));
    Collections.reverse(direct.getAtomRecords());
    complex(
        new StructureAssembler(
                new SortedList<>(new IntArrayComparator()),
                null,
                direct.getAtomRecords(),
                false,
                false)
            .assemble(),
        2);
  }

  @Test
  void waterFirst() throws Exception {
    for (boolean explicit : new boolean[] {false, true})
      for (boolean assign : new boolean[] {false, true}) {
        var group = read(zinc(3, true, 2.1, explicit)).extractMols(false, assign);
        if (PIN) {
          var m = one(group, SOLVENT_GROUP);
          assertTrue(group.get(LIGAND_GROUP).isEmpty());
          assertEquals(2, m.getAllAtoms());
          assertEquals(0, m.getAllBonds());
          assertEquals(30, m.getAtomicNo(atom(m, 3)));
        } else complex(group, 3);
      }
  }

  @Test
  void waterControls() throws Exception {
    complex(read(zinc(2, true, 2.1, false)).extractMols(), 2);
    for (int metal : new int[] {2, 3}) {
      var g = read(zinc(metal, true, 6, false)).extractMols();
      assertEquals(30, one(g, LIGAND_GROUP).getAtomicNo(0));
      assertEquals(8, one(g, SOLVENT_GROUP).getAtomicNo(0));
    }
  }

  private static String joined() {
    return anchor() + het(2, "C", "LIG", -18.5, 0, 0);
  }

  @Test
  void recordedBridge() throws Exception {
    for (int first : new int[] {1, 2}) {
      var g = read(joined() + link(first, 3 - first)).extractMols();
      assertTrue(g.get(LIGAND_GROUP).isEmpty());
      var m = one(g, PROTEIN_GROUP);
      assertEquals(2, m.getAllAtoms());
      assertEquals(PIN ? 0 : 1, m.getAllBonds());
      if (!PIN) assertEquals(1, m.getBondOrder(bond(m, 1, 2)));
      for (int i = 0; i < 2; i++) assertEquals(PIN ? 4 : 3, m.getImplicitHydrogens(i));
    }
  }

  @Test
  void bridgeControls() throws Exception {
    var distinct = read(joined()).extractMols();
    assertEquals(1, one(distinct, PROTEIN_GROUP).getAllAtoms());
    assertEquals(1, one(distinct, LIGAND_GROUP).getAllAtoms());
    var external = new SortedList<int[]>(new IntArrayComparator());
    external.add(new int[] {1, 2});
    var direct =
        new StructureAssembler(
                new SortedList<>(new IntArrayComparator()),
                external,
                read(joined()).getAtomRecords(),
                false,
                false)
            .assemble();
    var merged = one(direct, PROTEIN_GROUP);
    assertEquals(1, merged.getAllBonds());
    assertEquals(1, merged.getBondOrder(bond(merged, 1, 2)));
    var g = read(amine() + link(1, 2)).extractMols();
    assertEquals(1, one(g, PROTEIN_GROUP).getAllBonds());
  }

  private static void detached(Map<String, List<Molecule3D>> g) {
    for (String kind : List.of(PROTEIN_GROUP, LIGAND_GROUP)) {
      var m = one(g, kind);
      assertTrue(m.isCovalentLigand());
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      int dummy = atom(m, -1);
      assertEquals(0, m.getAtomicNo(dummy));
      assertEquals("LNK", m.getAtomName(dummy));
      assertEquals(-19.25, m.getAtomX(dummy), 0);
      assertEquals(1, m.getBondOrder(0));
    }
  }

  @Test
  void detachedReuse() throws Exception {
    var entry = read(joined() + link(1, 2));
    detached(entry.extractMols(true, false));
    for (var record : entry.getAtomRecords())
      assertEquals(PIN, record.getCovalentBridgeAtom() != null);
    var m = one(entry.extractMols(), PROTEIN_GROUP);
    assertEquals(PIN ? 4 : 2, m.getAllAtoms());
    assertEquals(PIN, m.isCovalentLigand());
    detached(entry.extractMols(true, false));
  }

  @Test
  void detachControls() throws Exception {
    var entry = read(joined() + link(1, 2));
    var joined = one(entry.extractMols(false, true), PROTEIN_GROUP);
    assertEquals(2, joined.getAllAtoms());
    assertFalse(joined.isCovalentLigand());
    detached(entry.extractMols(true, true));
    detached(entry.extractMols(true, false));
    assertEquals(2, joined.getAllAtoms());
  }

  private static String oxygen(int id, double x, double y, double z) {
    return line(false, id, " O  ", "UNK", id, x, y, z, "O");
  }

  private static String pair() {
    return oxygen(1, 2.73, 0, 0) + oxygen(2, -1.365, 2.364, 0);
  }

  private static String centre() {
    return het(8, "O", "HOH", 0, 0, 0);
  }

  private static String neighbor() {
    return het(4, "O", "HOH", -1.365, -2.364, 0);
  }

  private static void solvents(String s, boolean assign, Integer... serials) throws Exception {
    var g = read(s).extractMols(false, assign);
    Set<Integer> actual = new TreeSet<>();
    for (var m : g.get(SOLVENT_GROUP)) {
      assertEquals(1, m.getAllAtoms());
      assertEquals(8, m.getAtomicNo(0));
      assertTrue(actual.add(m.getAtomSequence(0)));
    }
    assertEquals(Set.of(serials), actual);
    var p = one(g, PROTEIN_GROUP);
    assertEquals(s.lines().count(), p.getAllAtoms() + actual.size());
    assertEquals(0, p.getAllBonds());
  }

  @Test
  void lowAngles() throws Exception {
    for (double degrees : new double[] {0, 15, 45, 90, 95.9})
      assertEquals(PIN, qualifiesAsWaterAngle(Math.toRadians(degrees)));
    // One 120 degree pair and two right angles around the water oxygen.
    solvents(
        pair() + oxygen(3, 0, 0, 2.73) + centre(), true, PIN ? new Integer[0] : new Integer[] {8});
  }

  @Test
  void angleControls() throws Exception {
    for (double degrees : new double[] {96.1, 105, 111, 120, 125.9})
      assertTrue(qualifiesAsWaterAngle(Math.toRadians(degrees)));
    for (double degrees : new double[] {126.1, 140, 180})
      assertFalse(qualifiesAsWaterAngle(Math.toRadians(degrees)));
    assertFalse(qualifiesAsWaterAngle(Double.NaN));
    String triad = pair() + oxygen(3, -1.365, -2.364, 0) + centre();
    solvents(triad, true);
    solvents(triad, false, 8);
    solvents(pair() + oxygen(3, -2.73, 0, 0) + centre(), true, 8);
    for (int element : new int[] {7, 8, 16}) {
      double target = element == 7 ? 2.87 : 2.73;
      double tolerance = element == 7 ? .22 : element == 8 ? .16 : .18;
      assertTrue(qualifiesAsWaterNeighbour(element, target));
      for (int sign : new int[] {-1, 1}) {
        assertTrue(qualifiesAsWaterNeighbour(element, target + sign * (tolerance - .001)));
        assertFalse(qualifiesAsWaterNeighbour(element, target + sign * (tolerance + .001)));
      }
    }
  }

  @Test
  void unqualifiedNeighbor() throws Exception {
    for (String water : List.of(neighbor() + centre(), centre() + neighbor()))
      solvents(pair() + water, true, PIN ? new Integer[] {4} : new Integer[] {4, 8});
  }

  @Test
  void neighborControls() throws Exception {
    solvents(pair() + centre(), true, 8);
    solvents(pair() + neighbor() + centre(), false, 4, 8);
    String both =
        pair() + oxygen(5, -4.095, -2.364, 0) + oxygen(6, 0, -4.728, 0) + neighbor() + centre();
    solvents(both, true);
    solvents(both, false, 4, 8);
    solvents(
        pair()
            + oxygen(5, -4.095, -2.364, 0)
            + oxygen(6, 0, -4.728, 0)
            + oxygen(7, -.53, -.928, 2.167)
            + neighbor()
            + centre(),
        true);
  }
}
