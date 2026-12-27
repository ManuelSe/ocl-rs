import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.ModelSolutionSimilarity;
import com.actelion.research.util.graph.complete.SolutionCompleteGraph;
import java.util.*;
import org.junit.jupiter.api.Test;

class AssignmentTest {
  private static final boolean PIN = true;

  private static SolutionCompleteGraph mapping(int... pairs) {
    var s = new SolutionCompleteGraph();
    for (int i = 0; i < pairs.length; i += 2) s.add((byte) pairs[i], (byte) pairs[i + 1]);
    return s;
  }

  @Test
  void permutationControl() {
    var a = mapping(3, 1, 0, 2);
    var b = mapping(0, 2, 3, 1);
    a.setNodesQuery(6);
    a.setSimilarity(.75);
    b.setSimilarity(.25);
    assertEquals("2 -1 -1 1", a.toString());
    assertEquals(2, a.getSizeHeap());
    assertEquals(3, a.getIndexQueryFromHeap(0));
    assertEquals(1, a.getIndexBaseFromHeap(0));
    assertEquals(0, b.getIndexQueryFromHeap(0));
    assertEquals(2, b.getIndexBaseFromHeap(0));
    assertEquals(1, b.getIndexCorrespondingBaseNode(3));
    assertEquals(-1, b.getIndexCorrespondingBaseNode(1));
    assertEquals(a, b);
    assertEquals(b, a);
    assertEquals(a.hashCode(), b.hashCode());
    assertTrue(a.compareTo(b) > 0);
    assertTrue(b.compareTo(a) < 0);
    assertNotEquals(a, mapping(0, 0, 3, 1));
    assertNotEquals(a, mapping(3, 1));
    assertNotEquals(a, mapping(0, 2, 2, 1));
    var set = new HashSet<>(List.of(a, b));
    assertEquals(1, set.size());
    assertTrue(set.contains(mapping(0, 2, 3, 1)));
  }

  @Test
  void copyAndReuse() {
    var a = mapping(126, 5, 1, 126);
    a.setSimilarity(.875);
    a.setNodesQuery(127);
    var b = mapping(3, 2, 4, 3);
    b.copyIntoThis(a);
    var c = new ModelSolutionSimilarity(a, new float[] {.75f, 1f});
    assertEquals(.75f, c.getSimilarityNode(0));
    assertEquals(1, c.getSimilarityNode(1));
    assertEquals(c, b);
    assertEquals(b, c);
    assertEquals(c.hashCode(), b.hashCode());
    assertNotSame(a.getSolution(), b.getSolution());
    assertArrayEquals(a.getSolution(), b.getSolution());
    assertEquals(-1, b.getIndexCorrespondingBaseNode(4));
    a.reset();
    assertEquals(mapping(), a);
    assertEquals(mapping().hashCode(), a.hashCode());
    assertEquals(0, a.getSimilarity());
    assertEquals(0, a.getSizeHeap());
    for (byte v : a.getSolution()) assertEquals(-1, v);
    a.add((byte) 0, (byte) 2);
    assertEquals(mapping(0, 2), a);
    assertEquals(127, b.getNodesQuery());
    assertEquals(5, b.getIndexCorrespondingBaseNode(126));
    assertEquals(126, b.getIndexCorrespondingBaseNode(1));
    assertEquals(.875, b.getSimilarity());
    assertEquals(0, b.compareTo(c));
  }

  // Each query point is unmatched or selects an unused base point.
  private static void enumerate(Map<List<Integer>, SolutionCompleteGraph> all, List<Integer> keys) {
    if (keys.size() == 4) {
      var s = mapping();
      for (int q = 0; q < 4; q++) if (keys.get(q) >= 0) s.add((byte) q, keys.get(q).byteValue());
      all.put(List.copyOf(keys), s);
      return;
    }
    for (int v = -1; v < 4; v++)
      if (v < 0 || !keys.contains(v)) {
        keys.add(v);
        enumerate(all, keys);
        keys.remove(keys.size() - 1);
      }
  }

  @Test
  void assignmentIdentity() {
    var cases = new LinkedHashMap<List<Integer>, SolutionCompleteGraph>();
    enumerate(cases, new ArrayList<>());
    assertEquals(209, cases.size());
    int wrong = 0, differentHashes = 0;
    for (var a : cases.entrySet())
      for (var b : cases.entrySet()) {
        if (a.getKey().equals(b.getKey())) assertEquals(a.getValue(), b.getValue());
        else if (a.getValue().equals(b.getValue())) {
          wrong++;
          if (a.getValue().hashCode() != b.getValue().hashCode()) differentHashes++;
        }
      }
    assertEquals(PIN ? 288 : 0, wrong);
    assertEquals(wrong, differentHashes);
    assertEquals(209, new HashSet<>(cases.values()).size());
    var x = mapping(0, 0);
    var y = mapping(0, 1);
    assertEquals(PIN, List.of(x).contains(y));
    assertFalse(new HashSet<>(List.of(x)).contains(y));
    assertEquals(PIN, mapping(1, 2, 126, 5).equals(mapping(1, 2, 126, 6)));
    if (PIN) {
      assertThrows(NullPointerException.class, () -> x.equals(null));
      assertThrows(ClassCastException.class, () -> x.equals("x"));
    } else {
      assertFalse(x.equals(null));
      assertFalse(x.equals("x"));
    }
  }
}
