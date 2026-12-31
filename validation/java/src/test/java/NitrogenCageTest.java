import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class NitrogenCageTest {
  static final int[][] ORDERS = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};

  static StereoMolecule build(int[] lengths, int other, int order, int flags) {
    int count = lengths[0] + lengths[1] + lengths[2] - 1 + (other >= 2 ? 1 : 0);
    int[] index = new int[count];
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < count; i++) {
      int label = (flags & 1) == 0 ? i : count - 1 - i;
      index[label] = m.addAtom(label == 0 || label == 1 && (other == 1 || other == 2) ? 7 : 6);
    }
    if (other == 2) m.setAtomCharge(index[1], 1);
    List<int[]> edges = new ArrayList<>();
    int next = 2;
    for (int path : ORDERS[order]) {
      int left = 0;
      for (int i = 1; i <= lengths[path]; i++) {
        int right = i == lengths[path] ? 1 : next++;
        edges.add(new int[] {index[left], index[right], 1});
        left = right;
      }
    }
    if (other >= 2) edges.add(new int[] {index[1], index[next++], other == 2 ? 1 : 2});
    if (next != count) throw new AssertionError();
    if ((flags & 2) != 0) Collections.reverse(edges);
    for (int[] e : edges) m.addBond(e[0], e[1], e[2]);
    return m;
  }

  static StereoMolecule frame(int[] lengths, int order, int flags, int mirror) {
    StereoMolecule m = build(lengths, 3, order, flags);
    int n = (flags & 1) == 0 ? 0 : m.getAllAtoms() - 1;
    int step = n == 0 ? 1 : -1;
    m.setAtomZ(n + step, 4);
    m.setAtomX(n + step * (m.getAllAtoms() - 1), 1.5 * mirror);
    m.setAtomZ(n + step * (m.getAllAtoms() - 1), 4);
    int next = 2;
    for (int path : ORDERS[order]) {
      double angle = path * 2 * Math.PI / 3;
      for (int i = 1; i < lengths[path]; i++) {
        int atom = n + step * next++;
        m.setAtomX(atom, mirror * Math.cos(angle));
        m.setAtomY(atom, Math.sin(angle));
        m.setAtomZ(atom, 4.0 * i / lengths[path]);
      }
    }
    return m;
  }

  // Longest allowed third path, derived from the source rules using edge
  // counts. Rows correspond to (a,b) in sorted order. Columns denote
  // tetrahedral non-inverting, neutral nitrogen and trigonal partners.
  static boolean rule(int a, int b, int c, int other) {
    int col = other == 1 ? 1 : other == 3 ? 2 : 0;
    int[] max =
        switch (10 * a + b) {
          case 12, 13 -> new int[] {4, 0, 0};
          case 22 -> new int[] {5, 0, 0};
          case 23 -> new int[] {5, 4, 0};
          case 24 -> new int[] {4, 0, 5};
          case 33 -> new int[] {5, 5, 7};
          case 34 -> new int[] {4, 4, 4};
          default -> new int[3];
        };
    return c <= max[col];
  }

  @Test
  void pathLimits() {
    for (int a = 1; a <= 9; a++)
      for (int b = Math.max(a, 2); b <= 9; b++)
        for (int c = b; c <= 9; c++)
          for (int other = 0; other < 4; other++) {
            boolean allowed = rule(a, b, c, other);
            String identity = null;
            for (int order = 0; order < 6; order++)
              for (int flags = 0; flags < 4; flags++)
                for (int helpers : new int[] {cHelperRings, cHelperCIP}) {
                  StereoMolecule m = build(new int[] {a, b, c}, other, order, flags);
                  int n = (flags & 1) == 0 ? 0 : m.getAllAtoms() - 1;
                  m.ensureHelperArrays(helpers);
                  assertEquals(a + b, m.getAtomRingSize(n));
                  assertEquals(3, m.getAtomRingBondCount(n));
                  assertEquals(allowed, m.isPyramidalBridgeHead(n));
                  if (identity == null) identity = m.getIDCode();
                  else assertEquals(identity, m.getIDCode());
                }
          }
  }

  @Test
  void flatQuery() {
    StereoMolecule m = build(new int[] {2, 2, 2}, 0, 0, 0);
    m.ensureHelperArrays(cHelperRings);
    assertTrue(m.isPyramidalBridgeHead(0));
    m.setAtomQueryFeature(0, cAtomQFFlatNitrogen, true);
    m.ensureHelperArrays(cHelperRings);
    assertFalse(m.isPyramidalBridgeHead(0));
    m.setAtomQueryFeature(0, cAtomQFFlatNitrogen, false);
    m.ensureHelperArrays(cHelperRings);
    assertTrue(m.isPyramidalBridgeHead(0));
  }

  @Test
  void cages() {
    // Subdivide every edge of K4 once (hexamethylenetetramine).
    for (int missing = -1; missing < 6; missing++) {
      StereoMolecule m = new StereoMolecule();
      for (int i = 0; i < 4; i++) m.addAtom(7);
      int edge = 0;
      for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++) {
          if (edge++ == missing) continue;
          int bridge = m.addAtom(6);
          m.addBond(i, bridge, 1);
          m.addBond(bridge, j, 1);
        }
      m.ensureHelperArrays(cHelperCIP);
      for (int i = 0; i < 4; i++) assertEquals(missing == -1, m.isPyramidalBridgeHead(i));
    }
  }

  @Test
  void cycles() {
    for (String s : new String[] {"N1(C2CCCCC2)CCCCC1", "N1(C)CCCCC1", "CN(C)C", "n1ccccc1"}) {
      StereoMolecule m = new SmilesParser().parseMolecule(s);
      m.ensureHelperArrays(cHelperCIP);
      for (int i = 0; i < m.getAtoms(); i++)
        if (m.getAtomicNo(i) == 7) assertFalse(m.isPyramidalBridgeHead(i));
    }
  }

  @Test
  void reflection() {
    for (int a = 2; a <= 7; a++)
      for (int b = a + 1; b <= 8; b++)
        for (int c = b + 1; c <= 9; c++)
          for (int mode : new int[] {0, Canonizer.ASSIGN_PARITIES_TO_TETRAHEDRAL_N}) {
            boolean stereo = mode != 0 || rule(a, b, c, 3);
            Set<String> ids = new HashSet<>();
            Set<Integer> parity = new HashSet<>();
            Map<Integer, String> byMirror = new HashMap<>();
            for (int order = 0; order < 6; order++)
              for (int flags = 0; flags < 4; flags++)
                for (int mirror : new int[] {-1, 1}) {
                  StereoMolecule m = frame(new int[] {a, b, c}, order, flags, mirror);
                  m.ensureHelperArrays(cHelperRings);
                  int n = (flags & 1) == 0 ? 0 : m.getAtoms() - 1;
                  Canonizer can = new Canonizer(m, mode);
                  parity.add(can.getTHParity(n));
                  ids.add(can.getIDCode());
                  assertEquals(
                      byMirror.computeIfAbsent(mirror, k -> can.getIDCode()), can.getIDCode());
                }
            assertEquals(
                stereo ? Set.of(cAtomParity1, cAtomParity2) : Set.of(cAtomParityNone), parity);
            assertEquals(stereo ? 2 : 1, ids.size());
          }
  }
}
