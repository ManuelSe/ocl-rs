import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.chem.*;
import com.actelion.research.util.datamodel.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ModelRowIdentityTest {
  private static final boolean PIN = true;
  private static final int[] N = {3, 1, 4, 2};
  private static final List<Integer> IDS = List.of(720, 31, 921, 85);
  private static final List<Integer> LABELS = List.of(7, 7, 8, 8);

  // Primary alcohols. Columns are heavy-atom count and integer formula mass.
  // The two responses are synthetic and deliberately tied in column one.
  private static ModelXYClassLabel panel() {
    var m = new ModelXYClassLabel();
    m.X = new Matrix(4, 2);
    m.Y = new Matrix(4, 2);
    for (int i = 0; i < 4; i++) {
      int n = N[i];
      var mol = new SmilesParser().parseMolecule("C".repeat(n) + "O");
      mol.ensureHelperArrays(Molecule.cHelperNeighbours);
      m.X.set(i, 0, mol.getAtoms());
      m.X.set(i, 1, mol.getMolweight());
      m.Y.set(i, 0, 5 + 2 * n);
      m.Y.set(i, 1, n % 2);
    }
    m.liIndex = new ArrayList<>(IDS);
    m.liClassLabel = new ArrayList<>(LABELS);
    return m;
  }

  private static void row(ModelXY d, int i, int origin) {
    int n = N[origin];
    assertArrayEquals(new double[] {n + 1, 14 * n + 18}, d.X.getRow(i));
    assertArrayEquals(new double[] {5 + 2 * n, n % 2}, d.Y.getRow(i));
  }

  private static void source(ModelXYClassLabel d) {
    assertEquals(IDS, d.liIndex);
    assertEquals(LABELS, d.liClassLabel);
    for (int i = 0; i < 4; i++) row(d, i, i);
  }

  @Test
  void nestedSelection() {
    var d = panel();
    var order = new ArrayList<>(List.of(2, 0, 2, 1));
    var a = d.sub(order);
    order.clear();
    row(a, 0, 2);
    row(a, 1, 0);
    row(a, 2, 2);
    row(a, 3, 1);
    assertEquals(PIN ? List.of(2, 0, 2, 1) : List.of(921, 720, 921, 31), a.liIndex);
    assertEquals(PIN ? null : List.of(8, 7, 8, 7), a.liClassLabel);
    var b = a.sub(1, 4);
    assertInstanceOf(ModelXYClassLabel.class, b);
    row(b, 0, 0);
    row(b, 1, 2);
    row(b, 2, 1);
    assertEquals(PIN ? List.of(1, 2, 3) : List.of(720, 921, 31), b.liIndex);
    assertEquals(PIN ? null : List.of(7, 8, 7), ((ModelXYClassLabel) b).liClassLabel);
    a.X.set(0, 0, -1);
    a.Y.set(0, 1, 99);
    a.liIndex.set(0, 42);
    if (!PIN) a.liClassLabel.set(0, 77);
    row(a, 2, 2);
    row(b, 1, 2);
    source(d);
  }

  @Test
  void targets() {
    var d = panel();
    for (boolean base : new boolean[] {true, false}) {
      var t = panel();
      List<Integer> order = List.of(3, 1, 1, 0);
      if (base) d.sub(order, (ModelXYIndex) t);
      else d.sub(order, t);
      for (int i = 0; i < 4; i++) row(t, i, order.get(i));
      assertEquals(PIN ? IDS : List.of(85, 31, 31, 720), t.liIndex);
      assertEquals(PIN ? LABELS : List.of(8, 7, 7, 7), t.liClassLabel);
      t.liIndex.set(0, 0);
      t.liClassLabel.set(1, 0);
      t.X.set(1, 0, 9);
      t.Y.set(1, 0, 12);
      row(t, 2, 1);
      source(d);
    }
    var unlabelled = new ModelXYIndex(d.X, d.Y);
    var t = panel();
    unlabelled.sub(List.of(2, 1, 3, 0), t);
    assertEquals(PIN ? IDS : List.of(2, 1, 3, 0), t.liIndex);
    assertEquals(PIN ? LABELS : null, t.liClassLabel);
  }

  @Test
  void sharedRows() {
    for (boolean same : new boolean[] {false, true}) {
      var d = panel();
      ModelXYIndex t = same ? d : new ModelXYIndex(d.X, d.Y);
      d.sub(List.of(3, 2, 1, 0), t);
      row(t, 0, 3);
      row(t, 1, 2);
      row(t, 2, PIN ? 2 : 1);
      row(t, 3, PIN ? 3 : 0);
      if (!PIN) {
        assertEquals(List.of(85, 921, 31, 720), t.liIndex);
        if (!same) source(d);
        else assertEquals(List.of(8, 8, 7, 7), d.liClassLabel);
      }
    }
  }

  @Test
  void sorted() {
    var d = panel();
    var a = d.getSortedByY(1);
    // Equal responses keep their input order.
    int[] rank = {2, 3, 0, 1};
    for (int i = 0; i < 4; i++) row(a, i, rank[i]);
    assertEquals(List.of(921, 85, 720, 31), a.liIndex);
    if (!PIN)
      assertEquals(List.of(8, 8, 7, 7), assertInstanceOf(ModelXYClassLabel.class, a).liClassLabel);
    var b = new ModelXYIndex(d.X, d.Y).getSortedByY(0);
    assertEquals(PIN ? List.of(0, 0, 0, 0) : List.of(1, 3, 0, 2), b.liIndex);
    a.X.set(1, 1, 0);
    a.liIndex.set(1, 0);
    source(d);
  }

  @Test
  void splits() {
    var d = panel();
    for (int k = 1; k < 4; k++)
      for (int round = 0; round < 12; round++) {
        var parts =
            round == 0
                ? ModelXYIndexHelper.splitLowHighY(d, k / 4.0)
                : ModelXYIndexHelper.splitShuffled(d, k / 4.0);
        assertEquals(k, parts[0].size());
        assertEquals(4 - k, parts[1].size());
        Set<Integer> seen = new HashSet<>();
        for (var part : parts) {
          if (PIN) assertNull(part.liIndex);
          else assertNotNull(part.liIndex);
          for (int j = 0; j < part.size(); j++) {
            int n = (int) part.X.get(j, 0) - 1;
            assertTrue(seen.add(n));
            if (round == 0) assertEquals(seen.size(), n);
            int origin = List.of(3, 1, 4, 2).indexOf(n);
            row(part, j, origin);
            if (!PIN) {
              assertEquals(IDS.get(origin), part.liIndex.get(j));
              assertEquals(
                  LABELS.get(origin),
                  assertInstanceOf(ModelXYClassLabel.class, part).liClassLabel.get(j));
            }
          }
        }
        assertEquals(Set.of(1, 2, 3, 4), seen);
        parts[0].X.set(0, 0, -3);
        if (!PIN) parts[0].liIndex.set(0, -5);
        source(d);
      }
  }

  @Test
  void optionalMetadata() {
    var d = panel();
    var tagged = new ModelXYColTags();
    tagged.X = d.X;
    tagged.Y = d.Y;
    tagged.liClassLabel = d.liClassLabel;
    tagged.liTagY = new ArrayList<>(List.of("response", "parity"));
    for (var a :
        List.of(
            new ModelXYIndex(d.X, d.Y),
            new ModelXYIndex(4, 2, 2),
            new ModelXYIndex(new ModelXY(d.X, d.Y)),
            tagged)) {
      if (PIN) assertThrows(NullPointerException.class, a::getDeepClone);
      else {
        var b = a.getDeepClone();
        assertNull(b.liIndex);
        assertNotSame(a.X, b.X);
        assertNotSame(a.Y, b.Y);
      }
    }
    tagged.liIndex = d.liIndex;
    if (PIN) assertThrows(NullPointerException.class, () -> new ModelXYColTags(tagged));
    else {
      var b = new ModelXYColTags(tagged);
      assertNull(b.liTagX);
      b.liTagY.set(0, "changed");
      assertEquals("response", tagged.liTagY.get(0));
    }
  }

  @Test
  void fullClone() {
    var d = panel();
    var t = new ModelXYColTags();
    t.X = d.X;
    t.Y = d.Y;
    t.liIndex = d.liIndex;
    t.liClassLabel = d.liClassLabel;
    t.liTagX = new ArrayList<>(List.of("heavy", "mass"));
    t.liTagY = new ArrayList<>(List.of("response", "parity"));
    var b = t.getDeepClone();
    source(b);
    b.liIndex.clear();
    b.liClassLabel.clear();
    b.liTagX.clear();
    b.liTagY.clear();
    b.X.set(0, 0, 0);
    b.Y.set(0, 1, 0);
    source(d);
    assertEquals(2, t.liTagX.size());
    assertEquals(2, t.liTagY.size());
    source(new ModelXYClassLabel(d));
    assertEquals(IDS, new ModelXYIndex(d).liIndex);
  }

  @Test
  void prediction() {
    var d = panel();
    var onlyMass = new IntVec(1);
    onlyMass.setBit(1);
    var selected = d.getVariableSelectionOnX(onlyMass);
    assertEquals(IDS, selected.liIndex);
    assertEquals(1, selected.X.cols());
    selected.Y = new Matrix(4, 1);
    for (int i = 0; i < 4; i++) {
      assertEquals(14 * N[i] + 18, selected.X.get(i, 0));
      selected.Y.set(i, 0, 5 + 2 * N[i]);
    }
    var train = selected.sub(List.of(1, 0, 2));
    var test = selected.sub(List.of(3));
    var p = new ParameterPLS(1);
    p.setCenterData(true);
    var fit = new PLSRegressionModelCalculator(p);
    fit.createModel(train);
    assertEquals(1. / 7, fit.getB().get(0, 0), 1e-12);
    assertEquals(9, fit.calculateYHat(test.X).get(0, 0), 1e-12);
    assertEquals(PIN ? List.of(3) : List.of(85), test.liIndex);
    assertEquals(PIN ? List.of(1, 0, 2) : List.of(31, 720, 921), train.liIndex);
    selected.liIndex.clear();
    selected.X.set(0, 0, -1);
    source(d);
  }

  @Test
  void partialTarget() {
    var d = panel();
    for (boolean incoming : new boolean[] {true, false})
      for (boolean existing : new boolean[] {true, false}) {
        var source = d.getDeepClone();
        var t = new ModelXYColTags();
        t.X = new Matrix(4, 2);
        t.Y = new Matrix(4, 2);
        for (int i = 0; i < 4; i++) {
          t.X.setRow(i, new double[] {100 + i, 110 + i});
          t.Y.setRow(i, new double[] {200 + i, 210 + i});
        }
        var oldIDs = List.of(51, 52, 53, 54);
        var oldLabels = List.of(9, 9, 10, 10);
        t.liIndex = existing ? oldIDs : null;
        t.liClassLabel = existing ? oldLabels : null;
        t.liTagX = List.of("heavy", "mass");
        t.liTagY = List.of("response", "parity");
        if (!incoming) {
          source.liClassLabel = null;
          source.liIndex = null;
        }
        source.sub(List.of(2, 0), t);
        row(t, 0, 2);
        row(t, 1, 0);
        for (int i = 2; i < 4; i++) {
          assertArrayEquals(new double[] {100 + i, 110 + i}, t.X.getRow(i));
          assertArrayEquals(new double[] {200 + i, 210 + i}, t.Y.getRow(i));
        }
        assertEquals(List.of("heavy", "mass"), t.liTagX);
        assertEquals(List.of("response", "parity"), t.liTagY);
        if (PIN) {
          assertEquals(existing ? oldIDs : null, t.liIndex);
          assertEquals(existing ? oldLabels : null, t.liClassLabel);
        } else {
          assertEquals(
              List.of(incoming ? 921 : 2, incoming ? 720 : 0, existing ? 53 : 2, existing ? 54 : 3),
              t.liIndex);
          List<Integer> expected =
              incoming || existing
                  ? Arrays.asList(
                      incoming ? 8 : null,
                      incoming ? 7 : null,
                      existing ? 10 : null,
                      existing ? 10 : null)
                  : null;
          assertEquals(expected, t.liClassLabel);
          assertEquals(expected, t.getDeepClone().liClassLabel);
        }
      }
    source(d);
  }

  @Test
  void targetSize() {
    var d = panel();
    var target = new ModelXYIndex();
    target.X = new Matrix(3, 2);
    target.Y = new Matrix(3, 2);
    assertThrows(RuntimeException.class, () -> d.sub(List.of(1, 2), target));
    assertArrayEquals(new double[2], target.X.getRow(0));
    assertArrayEquals(new double[2], target.Y.getRow(0));
    source(d);
  }
}
