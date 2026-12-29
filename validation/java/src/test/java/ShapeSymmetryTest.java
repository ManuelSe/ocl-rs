import static com.actelion.research.chem.prediction.MolecularPropertyHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.prediction.MolecularShapeCalculator;
import com.actelion.research.chem.properties.complexity.SymmetryCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;

class ShapeSymmetryTest {
  private static StereoMolecule molecule(String smiles) {
    var parser = new SmilesParser();
    parser.setRandomSeed(84);
    return Objects.requireNonNull(parser.parseMolecule(smiles));
  }

  private static boolean[][] tree(int n, int number) {
    int[] sequence = new int[n - 2], degree = new int[n];
    Arrays.fill(degree, 1);
    for (int k = 0; k < sequence.length; k++) {
      sequence[k] = number % n;
      number /= n;
      if (++degree[sequence[k]] > 4) return null;
    }
    boolean[][] edges = new boolean[n][n];
    for (int parent : sequence) {
      int child = 0;
      while (degree[child] != 1) child++;
      edges[child][parent] = edges[parent][child] = true;
      degree[parent]--;
      degree[child]--;
    }
    int a = 0, b = n - 1;
    while (degree[a] != 1) a++;
    while (degree[b] != 1) b--;
    edges[a][b] = edges[b][a] = true;
    return edges;
  }

  private static int diameter(boolean[][] edges) {
    int n = edges.length;
    int[][] distances = new int[n][n];
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) distances[i][j] = i == j ? 0 : edges[i][j] ? 1 : n;
    for (int k = 0; k < n; k++)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          distances[i][j] = Math.min(distances[i][j], distances[i][k] + distances[k][j]);
    int max = 0;
    for (int[] row : distances) for (int d : row) max = Math.max(max, d);
    assertTrue(max < n);
    return max;
  }

  // Each automorphism is a permutation preserving atom labels and adjacency.
  // The smallest reachable vertex index identifies its orbit.
  private static void visit(
      boolean[][] edges, int[] labels, int[] images, int[] least, int depth, int used) {
    if (depth == edges.length) {
      for (int i = 0; i < images.length; i++) least[i] = Math.min(least[i], images[i]);
      return;
    }
    outer:
    for (int v = 0; v < labels.length; v++) {
      if ((used & (1 << v)) != 0 || labels[v] != labels[depth]) continue;
      for (int i = 0; i < depth; i++) if (edges[depth][i] != edges[v][images[i]]) continue outer;
      images[depth] = v;
      visit(edges, labels, images, least, depth + 1, used | (1 << v));
    }
  }

  private static void check(boolean[][] edges, int[] labels) {
    int n = labels.length;
    int[] least = new int[n];
    Arrays.fill(least, n);
    visit(edges, labels, new int[n], least, 0, 0);
    assertTrue(Arrays.stream(least).allMatch(v -> v < n));
    long classes = Arrays.stream(least).distinct().count();
    var m = new StereoMolecule();
    for (int label : labels) m.addAtom(label);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) if (edges[i][j]) m.addBond(i, j, Molecule.cBondTypeSingle);
    float shape = (diameter(edges) + 1f) / n;
    assertEquals(shape, MolecularShapeCalculator.assessShape(m));
    assertEquals(shape, calculateProperty(m, MOLECULAR_PROPERTY_SHAPE));
    assertEquals((n - classes) / (double) n, SymmetryCalculator.getRatioSymmetricAtoms(m));
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++)
        assertEquals(least[i] == least[j], m.getSymmetryRank(i) == m.getSymmetryRank(j));
    assertEquals(n, m.getAllAtoms());
    assertEquals(shape, MolecularShapeCalculator.assessShape(m));
  }

  @Test
  void carbonTrees() {
    int cases = 0;
    for (int n = 2; n <= 6; n++) {
      int[] labels = new int[n];
      Arrays.fill(labels, 6);
      int total = (int) Math.pow(n, n - 2);
      for (int i = 0; i < total; i++) {
        var edges = tree(n, i);
        if (edges == null) continue;
        check(edges, labels);
        cases++;
      }
    }
    assertEquals(1435, cases);
  }

  @Test
  void labelledCycles() {
    int count = 0;
    for (int n = 3; n <= 7; n++) {
      boolean[][] cycle = new boolean[n][n];
      for (int i = 0; i < n; i++) cycle[i][(i + 1) % n] = cycle[(i + 1) % n][i] = true;
      for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
          int[] labels = new int[n];
          Arrays.fill(labels, 6);
          labels[i] = labels[j] = 8;
          check(cycle, labels);
          count++;
        }
    }
    assertEquals(80, count);
  }

  private static void expect(String s, int atoms, int classes, int length) {
    var m = molecule(s);
    String code = m.getIDCode();
    assertEquals((float) length / atoms, MolecularShapeCalculator.assessShape(m));
    assertEquals((double) (atoms - classes) / atoms, SymmetryCalculator.getRatioSymmetricAtoms(m));
    assertEquals(atoms, m.getAtoms());
    assertEquals(code, m.getIDCode());
  }

  @Test
  void ringSystems() {
    expect("C1CC12CC2", 5, 2, 3);
    expect("c1ccc2ccccc2c1", 10, 3, 6);
    expect("C1CCC2CCCCC2C1", 10, 3, 6);
    expect("O1CCOCC1", 6, 2, 4);
  }

  @Test
  void isotopeAndStereo() {
    expect("CCC", 3, 2, 3);
    expect("[13CH3]CC", 3, 3, 3);
    expect("CC(C)C", 4, 2, 3);
    expect("[H]C(C)(C)C", 4, 2, 3);
    expect("[2H]C(C)(C)C", 5, 3, 3);
    expect("[3H]C(C)(C)C", 5, 3, 3);
    expect("C[C@H](F)Cl", 4, 4, 3);
    expect("C[C@@H](F)Cl", 4, 4, 3);
  }

  @Test
  void simpleMode() {
    for (String s : List.of("FC(F)=CCl", "CC(C)=CBr")) {
      for (int helper :
          new int[] {
            Molecule.cHelperNeighbours,
            Molecule.cHelperRings,
            Molecule.cHelperCIP,
            Molecule.cHelperSymmetryStereoHeterotopicity
          }) {
        var m = molecule(s);
        m.ensureHelperArrays(helper);
        if (helper == Molecule.cHelperSymmetryStereoHeterotopicity)
          assertNotEquals(m.getSymmetryRank(0), m.getSymmetryRank(2));
        assertEquals(0.2, SymmetryCalculator.getRatioSymmetricAtoms(m));
        assertEquals(m.getSymmetryRank(0), m.getSymmetryRank(2));
        assertEquals(0.2, SymmetryCalculator.getRatioSymmetricAtoms(m));
      }
    }
  }

  @Test
  void components() {
    for (String s : List.of("CCC.Cl", "Cl.CCC")) {
      var m = molecule(s);
      assertEquals(0.75f, MolecularShapeCalculator.assessShape(m));
      assertEquals(4, m.getAllAtoms());
      assertEquals(1. / 3, SymmetryCalculator.getRatioSymmetricAtoms(m));
      assertEquals(3, m.getAllAtoms());
      assertEquals(molecule("CCC").getIDCode(), m.getIDCode());
      assertEquals(1f, MolecularShapeCalculator.assessShape(m));
    }
    var empty = new StereoMolecule();
    assertEquals(-1, MolecularShapeCalculator.assessShape(empty));
    assertTrue(Double.isNaN(SymmetryCalculator.getRatioSymmetricAtoms(empty)));
    var carbon = molecule("C");
    assertEquals(0, MolecularShapeCalculator.assessShape(carbon));
    assertEquals(0, SymmetryCalculator.getRatioSymmetricAtoms(carbon));
  }

  @Test
  void shapeProperty() {
    int id = MOLECULAR_PROPERTY_SHAPE;
    assertEquals(id, getTypeFromCode("shape"));
    assertEquals(id, getTypeFromName("Molecular shape"));
    assertEquals("", getPreferredMin(id));
    assertEquals("", getMinText(id));
    assertEquals("0.5", getPreferredMax(id));
    assertEquals("0.5", getMaxText(id));
    assertEquals(0f, getRangeMin(id));
    assertEquals(1f, getRangeMax(id));
    assertEquals(0.05f, getHalfFitnessWidth(id));
    assertEquals(1f, calculateProperty(molecule("CCCC"), id));
    assertEquals(0.75f, calculateProperty(molecule("CC(C)C"), id));
  }
}
