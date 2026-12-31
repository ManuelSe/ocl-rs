import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mcs.MappingNodeAccess;
import com.actelion.research.chem.mcs.SubStructSearchExhaustiveTreeWalker;
import java.util.*;
import org.junit.jupiter.api.Test;

class MappingNodeTest {
  @Test
  void stackOrder() {
    MappingNodeAccess.candidateOrder();
  }

  @Test
  void resetScope() {
    MappingNodeAccess.resetScope();
  }

  private static final int[] ELEMENTS = {8, 6, 7, 6};

  // Characters in each order are original vertex indices. Every edge is single.
  private static StereoMolecule graph(String order, String edges) {
    var mol = new StereoMolecule();
    for (char v : order.toCharArray()) mol.addAtom(ELEMENTS[v - '0']);
    for (String edge : edges.split(" "))
      mol.addBond(
          order.indexOf(edge.charAt(0)), order.indexOf(edge.charAt(1)), Molecule.cBondTypeSingle);
    mol.setFragment(order.length() == 3);
    mol.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(order.length(), mol.getAtoms());
    return mol;
  }

  private static List<String> orders(String symbols) {
    if (symbols.isEmpty()) return List.of("");
    var out = new ArrayList<String>();
    for (int i = 0; i < symbols.length(); i++)
      for (var rest : orders(symbols.substring(0, i) + symbols.substring(i + 1)))
        out.add(symbols.charAt(i) + rest);
    return out;
  }

  // Enumerate injections independently of the order in which the walker visits query atoms.
  private static List<int[]> embeddings(String query, boolean closed, String host, String edges) {
    boolean[][] adjacent = new boolean[4][4];
    for (String edge : edges.split(" ")) {
      int a = edge.charAt(0) - '0', b = edge.charAt(1) - '0';
      adjacent[a][b] = adjacent[b][a] = true;
    }
    var all = new ArrayList<int[]>();
    for (int o = 0; o < 4; o++)
      for (int c = 0; c < 4; c++)
        for (int n = 0; n < 4; n++) {
          if (o == c || o == n || c == n) continue;
          if (ELEMENTS[o] != 8 || ELEMENTS[c] != 6 || ELEMENTS[n] != 7) continue;
          if (!adjacent[o][c] || !adjacent[c][n] || (closed && !adjacent[n][o])) continue;
          int[] image = new int[3];
          image[query.indexOf('0')] = host.indexOf('0' + o);
          image[query.indexOf('1')] = host.indexOf('0' + c);
          image[query.indexOf('2')] = host.indexOf('0' + n);
          all.add(image);
        }
    return all;
  }

  private record Host(String edges, int triangles, int paths) {}

  @Test
  void ringThenPath() {
    var walker = new SubStructSearchExhaustiveTreeWalker();
    var four = orders("0123");
    int searches = 0;
    for (var query : orders("012"))
      for (var host : four)
        for (var targetCase :
            List.of(
                new Host("01 12 20 23", 1, 1),
                // O and N opposite in a square. Either carbon bridges them.
                new Host("01 12 23 30", 0, 2),
                // O and N adjacent in a square. No carbon bridges them.
                new Host("02 21 13 30", 0, 0))) {
          String edges = targetCase.edges;
          var target = graph(host, edges);
          for (boolean closed : new boolean[] {true, false}) {
            var all = embeddings(query, closed, host, edges);
            assertEquals(closed ? targetCase.triangles : targetCase.paths, all.size());
            walker.setMolecule(target);
            walker.setFragment(graph(query, closed ? "01 12 20" : "01 12"));
            int found = walker.findFragmentInMolecule();
            assertFalse(walker.isMaxCapacityMatchListContainerReached());
            // Each host has only one O and one N, so all embeddings share vertices.
            assertEquals(all.isEmpty() ? 0 : 1, found);
            assertEquals(found, walker.getMatches().size());
            for (var row : walker.getMatches())
              assertTrue(
                  all.stream().anyMatch(allowed -> Arrays.equals(row, allowed)),
                  query + " in " + host + " " + edges + " " + Arrays.toString(row));
            searches++;
          }
        }
    assertEquals(864, searches);
  }
}
