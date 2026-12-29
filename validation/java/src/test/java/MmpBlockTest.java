import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mmp.*;
import com.actelion.research.chem.mmp.MMPFragmenter.MoleculeIndexID;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmpBlockTest {
  private static void attach(StereoMolecule m, int index, int site) {
    int a = m.addAtom(142 + site);
    m.setAtomCustomLabel(a, site == 0 ? "#" : "#2");
    m.addBond(a, index, Molecule.cBondTypeSingle);
  }

  private static String group(String text, boolean two) {
    var m = new SmilesParser().parseMolecule(text);
    int last = m.getAllAtoms() - 1;
    attach(m, 0, 0);
    if (two) attach(m, last, 1);
    return new Canonizer(m, Canonizer.ENCODE_ATOM_CUSTOM_LABELS).getIDCode();
  }

  private static List<String[]> records(StringWriter buffer) {
    return buffer
        .toString()
        .lines()
        .filter(s -> !s.startsWith("<"))
        .map(s -> s.split("\t", -1))
        .toList();
  }

  @Test
  void rootedEnvironments() throws Exception {
    var registry = new MMPUniqueFragments();
    var chain = group("CCCCCC", false);
    assertNull(registry.getFragmentAtoms(chain));
    assertEquals(0, registry.addFragment(chain));
    assertEquals(0, registry.addFragment(chain));
    var primary = registry.fragmentIDToFragment(chain);
    assertEquals(6, primary.getFragmentAtoms());
    assertEquals(0, primary.getFragmentIndex());
    var environments = primary.getFragmentFP();
    assertEquals(5, environments.length);
    // Every increase in radius adds one carbon. The connector stays at a terminal position.
    for (int r = 1; r <= 5; r++) {
      var m = new IDCodeParser(false).getCompactMolecule(environments[r - 1]);
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      assertEquals(r + 1, m.getAtoms());
      assertEquals(r, m.getBonds());
      int connectors = 0, carbons = 0;
      for (int atom = 0; atom < m.getAtoms(); atom++) {
        if (m.getAtomicNo(atom) == 142) {
          connectors++;
          assertEquals(1, m.getConnAtoms(atom));
        }
        if (m.getAtomicNo(atom) == 6) carbons++;
      }
      assertEquals(1, connectors);
      assertEquals(r, carbons);
    }
    var imported = new MMPUniqueFragments();
    imported.addFragment(chain, primary);
    imported.addFragment(chain, primary);
    assertEquals(1, imported.getUniqueFragmentsCount());
    assertSame(primary, imported.fragmentIDToFragment(new String[] {chain}));
    var other = group("CO", false);
    assertEquals(1, registry.addFragment(other, 2, null));
    var buffer = new StringWriter();
    registry.writeUniqueFragments(new PrintWriter(buffer));
    var rows = records(buffer);
    assertEquals(3, rows.size());
    assertArrayEquals(
        new String[] {
          "fragmentID",
          "fragmentAtoms",
          "fragmentFP1",
          "fragmentFP2",
          "fragmentFP3",
          "fragmentFP4",
          "fragmentFP5"
        },
        rows.get(0));
    assertEquals(chain, rows.get(1)[0]);
    assertEquals("6", rows.get(1)[1]);
    assertArrayEquals(environments, Arrays.copyOfRange(rows.get(1), 2, 7));
    assertEquals(other, rows.get(2)[0]);
    assertEquals("2", rows.get(2)[1]);
    assertNotEquals(rows.get(2)[2], rows.get(2)[3]);
    for (int j = 4; j <= 6; j++) assertEquals(rows.get(2)[3], rows.get(2)[j]);
  }

  @Test
  void fragmentRows() throws Exception {
    String key = group("CCCC", false), second = group("CCCN", false);
    var single =
        new MoleculeIndexID(
            new String[] {key},
            new int[] {3},
            group("O", false),
            5,
            new int[] {4},
            1,
            new int[] {3},
            new int[] {4});
    var linker =
        new MoleculeIndexID(
            new String[] {key, second},
            new int[] {3, 8},
            group("CN", true),
            7,
            new int[] {4, 4},
            2,
            new int[] {3, 5},
            new int[] {4, 5});
    var buffer = new StringWriter();
    var fragments = new MMPFragments();
    try {
      assertEquals(0, fragments.getFragmentsCount());
      fragments.addFragments(11, single);
      fragments.addFragments(27, List.of(linker));
      assertEquals(2, fragments.getFragmentsCount());
    } finally {
      fragments.writeFragments(new PrintWriter(buffer));
    }
    var rows = records(buffer);
    assertEquals(3, rows.size());
    assertArrayEquals(
        new String[] {
          "key1FragmentIndex", "key2FragmentIndex", "valueFragmentIndex", "cutType", "moleculeIndex"
        },
        rows.get(0));
    assertArrayEquals(new String[] {"3", "", "5", "1", "11"}, rows.get(1));
    assertArrayEquals(new String[] {"3", "8", "7", "2", "27"}, rows.get(2));
  }

  @Test
  void enumeration() throws Exception {
    assertNull(new MMPEnumerator().getMMPEnumeration());
    var small = new HashMap<String, ArrayList<int[]>>();
    var large = new HashMap<String, ArrayList<int[]>>();
    small.put(
        "4\t", new ArrayList<>(List.of(new int[] {5, 11}, new int[] {6, 12}, new int[] {5, 13})));
    small.put("4\t9", new ArrayList<>(List.of(new int[] {8, 14})));
    large.put("4\t", new ArrayList<>(List.of(new int[] {7, 21})));
    large.put("4\t9", new ArrayList<>(List.of(new int[] {10, 22})));
    large.put("1\t", new ArrayList<>(List.of(new int[] {13, 25})));
    var same = new MMPEnumerator(new int[] {1, 1}, small, null, "1.1").getMMPEnumeration();
    assertEquals(Set.of("5\t1\t6\t1\t1", "6\t1\t5\t1\t1"), same.keySet());
    assertEquals(Set.of("11,12", "13,12"), examples(same.get("5\t1\t6\t1\t1")));
    assertEquals(Set.of("12,11", "12,13"), examples(same.get("6\t1\t5\t1\t1")));
    var forward = new MMPEnumerator(new int[] {1, 2}, small, large, "1.1").getMMPEnumeration();
    assertEquals(Set.of("5\t1\t7\t2\t1", "6\t1\t7\t2\t1", "8\t1\t10\t2\t2"), forward.keySet());
    assertEquals(Set.of("11,21", "13,21"), examples(forward.get("5\t1\t7\t2\t1")));
    assertArrayEquals(new String[] {"14", "22", "4\t9"}, forward.get("8\t1\t10\t2\t2").get(0));
    var reverse = new MMPEnumerator(new int[] {2, 1}, large, small, "1.1").getMMPEnumeration();
    assertEquals(Set.of("21,11", "21,13"), examples(reverse.get("7\t2\t5\t1\t1")));
    var legacy = new MMPEnumerator(new int[] {1, 2}, small, large, "1.0").getMMPEnumeration();
    var both = new HashSet<>(forward.keySet());
    both.addAll(reverse.keySet());
    assertEquals(both, legacy.keySet());
  }

  private static Set<String> examples(List<String[]> rows) {
    var result = new HashSet<String>();
    for (var row : rows) assertTrue(result.add(row[0] + "," + row[1]));
    return result;
  }

  @Test
  void serializedExamples() throws Exception {
    var data = new HashMap<String, List<String[]>>();
    data.put(
        "5\t1\t7\t2\t1",
        List.of(new String[] {"11", "21", "4\t"}, new String[] {"13", "21", "4\t"}));
    var output = new StringWriter();
    var writer = MmpRecordsAccess.writer();
    try {
      assertEquals(0, writer.getMMPsCount());
      writer.writeMMPEnumeration(data);
      assertEquals(1, writer.getMMPsCount());
      data.clear();
      data.put("8\t1\t10\t2\t2", Collections.singletonList(new String[] {"14", "22", "4\t9"}));
      writer.writeMMPEnumeration(data);
      assertEquals(2, writer.getMMPsCount());
    } finally {
      writer.writeMMPs(new PrintWriter(output));
    }
    var rows = records(output);
    assertEquals(3, rows.size());
    assertArrayEquals(new String[] {"5", "1", "7", "2", "1", "2", "11,21|13,21"}, rows.get(1));
    assertArrayEquals(new String[] {"8", "1", "10", "2", "2", "1", "14,22"}, rows.get(2));
  }

  @Test
  void aliasFields() {
    var m = new SmilesParser().parseMolecule("CCCCO");
    var canon = new Canonizer(m);
    String id = canon.getIDCode(), coords = canon.getEncodedCoordinates();
    var first = new MMP.MoleculeIndex(7, coords, id, "sample", new String[] {"3"});
    var alias = new MMP.MoleculeIndex(7, "repeat", new String[] {"8"});
    assertArrayEquals(
        new String[] {"7", "repeat", null, null, "8"}, MmpRecordsAccess.molecule(alias));
    alias.setIDCode(id);
    alias.setIDCoord(coords);
    assertArrayEquals(
        new String[] {"7", "sample", id, coords, "3"}, MmpRecordsAccess.molecule(first));
    assertArrayEquals(
        new String[] {"7", "repeat", id, coords, "8"}, MmpRecordsAccess.molecule(alias));
  }

  private static MMPReader.MatchedMolecularPair substitution(String next) {
    var registry = new MMPUniqueFragments();
    var source = group("CCCC", false);
    var target = group(next, false);
    int i = registry.addFragment(source), j = registry.addFragment(target);
    return new MMPReader.MatchedMolecularPair(
        source,
        i,
        4,
        registry.fragmentIDToFragment(source).getFragmentFP(),
        target,
        j,
        4,
        registry.fragmentIDToFragment(target).getFragmentFP(),
        List.of(),
        0,
        -1);
  }

  @Test
  void localSimilarity() {
    var near = substitution("CCOC");
    var farther = substitution("COCC");
    var farthest = substitution("OCCC");
    assertTrue(MMPReader.SIMILARITY_SORT.compare(near, farther) < 0);
    assertTrue(MMPReader.SIMILARITY_SORT.compare(farther, farthest) < 0);
    assertEquals(0, MMPReader.NUMBER_OF_EXAMPLES_SORT.compare(near, farthest));
  }
}
