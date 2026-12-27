import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Angle;
import com.actelion.research.chem.forcefield.mmff.type.Atom;
import com.actelion.research.chem.forcefield.mmff.type.Bond;
import com.actelion.research.chem.forcefield.mmff.type.Torsion;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffRingTypeTest {
  // Ring strings give atom indices in traversal order, using the original SMILES heavy-atom order.
  private record Graph(String smiles, int[] types, boolean aromatic, String... cycles) {
    int memberships(int... atoms) {
      int count = 0;
      for (String ring : cycles) if (includes(ring, atoms)) count++;
      return count;
    }

    private boolean includes(String ring, int[] atoms) {
      for (int a : atoms) if (ring.indexOf('0' + a) < 0) return false;
      return true;
    }

    boolean shares(int size, int... atoms) {
      for (String ring : cycles) if (ring.length() == size && includes(ring, atoms)) return true;
      return false;
    }

    boolean edge(int a, int b) {
      if (cycles.length == 0) return Math.abs(a - b) == 1;
      for (String ring : cycles) {
        int x = ring.indexOf('0' + a), y = ring.indexOf('0' + b);
        if (x >= 0 && y >= 0 && (Math.abs(x - y) == 1 || Math.abs(x - y) == ring.length() - 1))
          return true;
      }
      return false;
    }
  }

  private static int[] fill(int n, int value) {
    int[] result = new int[n];
    Arrays.fill(result, value);
    return result;
  }

  private static final List<Graph> PANEL =
      List.of(
          new Graph("CCCCC", fill(5, 1), false),
          new Graph("C1CC1", fill(3, 22), false, "012"),
          new Graph("C1CCC1", fill(4, 20), false, "0123"),
          new Graph("C1CCCC1", fill(5, 1), false, "01234"),
          new Graph("C1CCCCC1", fill(6, 1), false, "012345"),
          new Graph("c1ccccc1", fill(6, 37), true, "012345"),
          new Graph("c1ccoc1", new int[] {64, 64, 63, 59, 63}, true, "01234"),
          new Graph("c1ccc2ccccc2c1", fill(10, 37), true, "012389", "345678"),
          new Graph("C1CCC2(CC1)CCCC2", fill(10, 1), false, "012345", "36789"),
          new Graph("C1CC2CCC1C2", fill(7, 1), false, "012345", "23456", "01265"));

  @Test
  void atomMembership() throws Exception {
    for (Graph g : PANEL)
      for (boolean explicit : new boolean[] {false, true}) {
        var source = new SmilesParser().parseMolecule(g.smiles);
        if (explicit) ConformerGenerator.addHydrogenAtoms(source);
        var m = new MMFFMolecule(source);
        int n = g.types.length;
        assertEquals(n, m.getAtoms());
        assertEquals(g.cycles.length, m.getRingSet().getSize());
        for (int ring = 0; ring < g.cycles.length; ring++) {
          assertTrue(m.isSetRingMMFFAromaticity(ring));
          assertEquals(g.aromatic, m.ringIsMMFFAromatic(ring));
          assertEquals(
              g.aromatic ? RingBoolean.TRUE : RingBoolean.FALSE, Atom.ringIsMMFFAromatic(m, ring));
        }
        for (int a = 0; a < n; a++) {
          assertEquals(g.types[a], m.getAtomType(a), g.smiles);
          assertEquals(g.types[a], Atom.getType(m, a));
          int degree = g.types[a] == 59 ? 2 : g.aromatic ? 3 : 4;
          assertEquals(degree, Atom.degree(m, a));
          assertEquals(g.memberships(a), Atom.inRings(m, a));
          for (int size = 3; size <= 7; size++) {
            assertEquals(g.shares(size, a), Atom.inRingOfSize(m, a, size));
            assertEquals(g.aromatic && g.shares(size, a), Atom.isInAromaticRingOfSize(m, a, size));
            for (int b = 0; b < n; b++)
              if (a != b) assertEquals(g.shares(size, a, b), Atom.inSameRing(m, a, b, size));
          }
        }
        for (int h = n; h < m.getAllAtoms(); h++) {
          assertEquals(1, Atom.degree(m, h));
          assertEquals(0, Atom.inRings(m, h));
          assertEquals(5, m.getAtomType(h));
        }
      }
  }

  @Test
  void orientedPaths() throws Exception {
    var t = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    for (Graph g : PANEL) {
      var m = new MMFFMolecule(new SmilesParser().parseMolecule(g.smiles));
      int n = g.types.length;
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          if (i != j) {
            boolean edge = g.edge(i, j);
            assertEquals(edge, m.getBond(i, j) != -1);
            if (edge) {
              assertEquals(0, Bond.getType(t, m, i, j));
              assertEquals(0, Bond.getType(t, m, m.getBond(i, j)));
            }
            for (int k = 0; k < n; k++)
              if (i != k && j != k) {
                boolean angle = edge && g.edge(j, k);
                for (int size = 3; size <= 6; size++)
                  assertEquals(
                      angle && g.shares(size, i, j, k), Angle.inRingOfSize(m, i, j, k, size));
                if (angle) {
                  int expected = g.shares(3, i, j, k) ? 3 : g.shares(4, i, j, k) ? 4 : 0;
                  assertEquals(expected, Angle.getType(t, m, i, j, k));
                  assertEquals(expected == 3 ? 5 : expected, Angle.getStbnType(t, m, i, j, k));
                }
                for (int l = 0; l < n; l++)
                  if (i != l && j != l && k != l) {
                    boolean path = angle && g.edge(k, l);
                    int size =
                        !path ? 0 : g.shares(4, i, j, k, l) ? 4 : g.shares(5, i, j, k, l) ? 5 : 0;
                    assertEquals(size, Torsion.inRingOfSize(m, i, j, k, l), g.smiles);
                    if (path)
                      assertEquals(g.aromatic ? 0 : 10 * size, Torsion.getType(t, m, i, j, k, l));
                  }
              }
          }
    }
  }
}
