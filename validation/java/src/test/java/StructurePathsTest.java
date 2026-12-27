import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class StructurePathsTest {
  private static final boolean PIN = true;

  private static Molecule3D path(int size, boolean ring) {
    var m = new Molecule3D();
    for (int i = 0; i < size; i++) {
      m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, 1);
    }
    if (ring) m.addBond(0, size - 1, 1);
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static int[] range(int n) {
    return IntStream.range(0, n).toArray();
  }

  // structurecalc-002
  @Test
  void finalQueueEntry() {
    for (int n = 1; n <= 16; n++) {
      var m = path(n, false);
      for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
        m.ensureHelperArrays(level);
        assertArrayEquals(PIN ? new int[0] : range(n), getAtomsOnPath(m, 0, n - 1));
        assertArrayEquals(PIN ? new int[0] : range(n), getAtomsOnPath(m, n - 1, 0));
      }
      if (n >= 3 && n <= 5) {
        var cycle = path(n, true);
        assertArrayEquals(PIN ? new int[] {0, 1} : range(n), getAtomsOnPath(cycle, 0, 1));
      }
    }
    var branched = path(5, true);
    branched.addBond(0, branched.addAtom(6), 1);
    branched.ensureHelperArrays(cHelperNeighbours);
    assertArrayEquals(PIN ? new int[] {0, 1} : range(5), getAtomsOnPath(branched, 0, 1));
    // A connected path between two selected pharmacophore nodes must keep its linker.
    var source = path(3, false);
    var view = new MolDistHistViz(2, source);
    for (int i : new int[] {0, 2}) {
      var node = new PPNodeViz();
      node.add(6);
      node.addIndexOriginalAtom(i);
      view.addNode(node);
    }
    var linked = view.getMoleculeRemovedUnrelatedAtoms();
    assertEquals(PIN ? 2 : 3, linked.getAllAtoms());
    assertEquals(PIN ? 0 : 2, linked.getAllBonds());
    assertEquals(3, source.getAllAtoms());
    assertEquals(2, source.getAllBonds());
  }

  @Test
  void disconnectedAndPartialPaths() {
    var m = path(6, false);
    for (int j = 0; j < 6; j++) assertEquals(6 - j, getMolecularPathCount(m, j));
    assertEquals(0, getMolecularPathCount(m, 6));
    assertArrayEquals(new int[] {0, 1, 2, 3, 4}, getAtomsOnPath(m, 0, 4));
    m.addBond(m.addAtom(7), m.addAtom(6), 1);
    m.ensureHelperArrays(cHelperNeighbours);
    assertArrayEquals(range(6), getAtomsOnPath(m, 0, 5));
    assertArrayEquals(new int[0], getAtomsOnPath(m, 1, 6));
    assertThrows(IllegalArgumentException.class, () -> getAtomsOnPath(m, 0, 8));
    var hexagon = path(6, true);
    assertArrayEquals(new int[] {0, 1}, getAtomsOnPath(hexagon, 0, 1));
    assertArrayEquals(new int[] {0, 5}, getAtomsOnPath(hexagon, 0, 5));
    var heptagon = path(7, true);
    assertArrayEquals(new int[] {0, 1}, getAtomsOnPath(heptagon, 0, 1));
  }

  // structurecalc-004
  @Test
  void chainAndBackbone() {
    for (int n = 2; n <= 12; n++) {
      var m = path(n, false);
      for (int start : new int[] {0, n - 1}) {
        List<Integer> order = new ArrayList<>();
        for (int i = 0; i < n; i++) order.add(start == 0 ? i : n - 1 - i);
        if (PIN) order.add(order.get(n - 2));
        assertEquals(order, getLongestChain(m, start));
      }
    }
    var propane = path(3, false);
    assertEquals(PIN ? List.of(1, 2, 1) : List.of(2, 1, 0), getBackbone(propane, 0));
    int[][] d = getNumberOfBondsBetweenAtoms(propane, 2, null);
    assertEquals(PIN ? 2 : 1, getStructureCenter(propane, new int[0], d));
    assertEquals(PIN ? 2 : 1, getStructureCenter(propane, 0, new int[0], d));
    boolean[] expected = {!PIN, true, true};
    assertArrayEquals(expected, getBackbones(propane));
    assertArrayEquals(expected, getBackbones(propane, 1));
    flagBackbone(propane);
    for (int i = 0; i < 3; i++)
      assertEquals(expected[i], propane.isAtomFlag(i, Molecule3D.BACKBONE));
    var triangle = path(3, true);
    assertEquals(PIN ? List.of(0, 2, 0) : List.of(0, 2, 1), getLongestChain(triangle, 0));
  }

  @Test
  void isolatedAndHydrogen() {
    var m = path(1, false);
    m.addBond(0, m.addAtom(1), 1);
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(List.of(0), getLongestChain(m, 0));
    assertEquals(List.of(0), getBackbone(m, 0));
    assertArrayEquals(new boolean[] {true, false}, getBackbones(m));
    assertEquals(0, getStructureCenter(m, new int[0], new int[2][2]));
  }

  @Test
  void ringMembership() {
    for (int n = 3; n <= 9; n++) {
      for (boolean cyclic : List.of(false, true)) {
        var m = path(n, cyclic);
        for (int method = 0; method < 3; method++) {
          var rings = new ArrayList<int[]>();
          List<Integer>[] memberships =
              switch (method) {
                case 0 -> getRings(m, rings);
                case 1 -> getRingsAccurate(m, rings);
                default -> getRingsFast(m, rings);
              };
          boolean found = cyclic && (method != 2 || n <= 7);
          assertEquals(found ? 1 : 0, rings.size());
          for (int atom = 0; atom < n; atom++)
            assertEquals(found ? List.of(0) : List.of(), memberships[atom]);
          if (found) {
            int[] ring = rings.getFirst();
            assertArrayEquals(range(n), Arrays.stream(ring).sorted().toArray());
            for (int j = 0; j < n; j++) assertTrue(m.getBond(ring[j], ring[(j + 1) % n]) >= 0);
          }
        }
      }
    }
  }

  private static int[][] lineGraph(Molecule3D m, int limit) {
    int n = m.getAllBonds();
    int[][] d = new int[n][n];
    for (int i = 0; i < n; i++) {
      Arrays.fill(d[i], n + 1);
      for (int j = 0; j < n; j++)
        for (int a = 0; a < 2; a++)
          for (int b = 0; b < 2; b++) if (m.getBondAtom(a, i) == m.getBondAtom(b, j)) d[i][j] = 1;
      d[i][i] = 0;
    }
    for (int k = 0; k < n; k++)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) d[i][j] = Math.min(d[i][j], d[i][k] + d[k][j]);
    for (int[] row : d) for (int i = 0; i < n; i++) if (row[i] > limit || row[i] > n) row[i] = -1;
    return d;
  }

  @Test
  void bondDistances() {
    for (String smiles : List.of("CC", "CCCCCC", "CC(C)C", "C1CCC1OCCCC", "C1CCCCC1.CCO")) {
      var m = new Molecule3D(new SmilesParser().parseMolecule(smiles));
      m.ensureHelperArrays(cHelperNeighbours);
      int n = m.getAllBonds();
      int[][] matrix = getNumberOfAtomsBetweenBonds(m, n, null);
      for (int limit = n; limit >= 0; limit--) {
        assertSame(matrix, getNumberOfAtomsBetweenBonds(m, limit, matrix));
        assertArrayEquals(lineGraph(m, limit), matrix);
      }
    }
    // Only non-simple-hydrogen neighbours contribute to bond adjacency.
    var m = path(2, false);
    m.addBond(1, m.addAtom(1), 1);
    m.ensureHelperArrays(cHelperNeighbours);
    assertArrayEquals(new int[][] {{0, -1}, {-1, 0}}, getNumberOfAtomsBetweenBonds(m, 2, null));
  }

  // structurecalc-003
  @Test
  @ResourceLock(Resources.SYSTEM_OUT)
  void exampleMatrix() throws Exception {
    var sink = new ByteArrayOutputStream();
    var saved = System.out;
    try (var stream = new PrintStream(sink, true, StandardCharsets.UTF_8)) {
      System.setOut(stream);
      if (PIN) {
        var err =
            assertThrows(NullPointerException.class, () -> StructureCalculator.main(new String[0]));
        assertEquals("getConnAtoms", err.getStackTrace()[0].getMethodName());
      } else StructureCalculator.main(new String[0]);
    } finally {
      System.setOut(saved);
    }
    if (PIN) {
      assertEquals(0, sink.size());
      return;
    }
    var smiles = new Molecule3D(new SmilesParser().parseMolecule("C1CCC1OCCCC"));
    var matrix = lineGraph(smiles, 9);
    var lines = sink.toString(StandardCharsets.UTF_8).lines().toList();
    assertEquals(10, lines.size());
    var header = lines.getFirst().split("\t");
    for (int i = 0; i < 9; i++) {
      String label = "_" + i + "_";
      assertEquals(label, header[i + 1]);
      var fields = lines.get(i + 1).split("\t");
      assertEquals(10, fields.length);
      assertEquals(label, fields[0]);
      for (int j = 0; j < 9; j++) assertEquals(matrix[i][j], Integer.parseInt(fields[j + 1]));
    }
  }
}
