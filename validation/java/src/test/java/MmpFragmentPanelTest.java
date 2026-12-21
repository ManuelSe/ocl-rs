import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mmp.MMPFragmenter;
import com.actelion.research.chem.mmp.MMPFragmenter.MoleculeIndexID;
import com.actelion.research.chem.mmp.MMPUniqueFragments;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class MmpFragmentPanelTest {
  private static StereoMolecule parse(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static MMPFragmenter fragments(String smiles) {
    return new MMPFragmenter(parse(smiles));
  }

  private static StereoMolecule decode(String id) {
    var m = new IDCodeParser(false).getCompactMolecule(id);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  private static int size(String id, int markers) {
    var m = decode(id);
    var labels = new TreeSet<String>();
    int heavy = 0;
    for (int a = 0; a < m.getAllAtoms(); a++) {
      int z = m.getAtomicNo(a);
      if (z >= 142) {
        assertEquals(1, m.getAllConnAtoms(a));
        assertTrue(labels.add(m.getAtomCustomLabel(a)));
      } else if (z > 1) heavy++;
    }
    assertEquals(markers == 2 ? Set.of("#1","#2") : Set.of("#"), labels);
    return heavy;
  }

  @Test
  void exhaustiveChainCuts() {
    for (int n = 2; n <= 14; n++) {
      var f = fragments("C".repeat(n));
      assertEquals(IntStream.range(0, n-1).boxed().toList(), f.getRotBondsIndex());
      var expected = new ArrayList<String>();
      for (int left = 1; left < n; left++) {
        if (left >= 4) expected.add((left-1) + "/" + left + "/" + (n-left));
        if (n-left >= 4) expected.add((left-1) + "/" + (n-left) + "/" + left);
        for (int right = left+1; right < n; right++)
          if (left >= 4 && n-right >= 4)
            expected.add((left-1) + "," + (right-1) + "/" + (right-left));
      }
      var actual = new ArrayList<String>();
      for (var row : f.getMoleculeIndexesID(false)) {
        var keys = row.getKeysID();
        int[] bonds = row.getBondIndexes();
        assertEquals(keys.length, bonds.length);
        int value = size(row.getValueID(), keys.length);
        int sum = value;
        for (int i = 0; i < keys.length; i++) {
          int k = size(keys[i], 1);
          assertTrue(k >= 4);
          assertEquals(k, row.getKeysIDAtoms()[i]);
          sum += k;
        }
        assertEquals(n, sum);
        if (keys.length == 1)
          actual.add(bonds[0] + "/" + row.getKeysIDAtoms()[0] + "/" + value);
        else
          actual.add(Math.min(bonds[0], bonds[1]) + "," + Math.max(bonds[0], bonds[1]) + "/" + value);
      }
      Collections.sort(expected);
      Collections.sort(actual);
      assertEquals(expected, actual);
    }
  }

  @Test
  void ringAndHydrogenOrbits() {
    for (String smiles : List.of("c1ccccc1", "C1CCCCC1")) {
      var f = fragments(smiles);
      assertTrue(f.getRotBondsIndex().isEmpty());
      f.fragmentMolecule();
      var rows = f.getMoleculeIndexesID();
      assertEquals(1, rows.size());
      var row = rows.get(0);
      assertEquals(MMPFragmenter.createR1HMoleculeID(), row.getValueID());
      assertEquals(0, size(row.getValueID(),1));
      assertEquals(0, row.getValueIDAtoms());
      assertArrayEquals(new int[]{0,1,2,3,4,5}, row.getValueAtomIndexes());
      assertArrayEquals(new int[]{-1}, row.getBondIndexes());
      assertEquals(6, size(row.getKeysID()[0],1));
    }
    var f = fragments("CCCCC");
    f.fragmentMolecule(false);
    assertEquals(2, f.getMoleculeIndexesID(false).size());
    f.generateWholeMoleculeVariations();
    var orbits = new HashSet<String>();
    for (var row : f.getMoleculeIndexesID())
      if (row.getBondIndexes()[0] == -1)
        assertTrue(orbits.add(Arrays.toString(row.getValueAtomIndexes())));
    assertEquals(Set.of("[0, 4]", "[1, 3]", "[2]"), orbits);
    assertEquals(List.of(0), fragments("Cc1ccccc1").getRotBondsIndex());
    assertEquals(List.of(0,2), fragments("CC=CC").getRotBondsIndex());
  }

  @Test
  void cappedFragmentsAndMetadata() {
    var f = fragments("CCCCC");
    assertEquals(5, f.getMol().getAtoms());
    var caps = f.getMoleculeFragmentsID();
    var unique = new HashSet<String>();
    for (String[] entry : caps) {
      int n = size(entry[0], 1);
      assertEquals(parse("C".repeat(n)).getIDCode(), entry[1]);
      assertTrue(unique.add(entry[0]));
    }
    assertEquals(2, unique.size());
    var first = f.getMoleculeIndexesID(false).get(0);
    String[] keys = first.getKeysID();
    String value = first.getValueID();
    var row = new MoleculeIndexID(keys, new int[]{41}, value, 9, null, 1,
        new int[]{0}, new int[]{0});
    assertArrayEquals(new int[]{4}, row.getKeysIDAtoms());
    assertArrayEquals(new int[]{41}, row.getKeysIndex());
    assertEquals(9, row.getValueIndex());
    var extra = new MoleculeIndexID(keys, value, null, 1, new int[]{0}, new int[]{0});
    assertArrayEquals(row.getKeysIDAtoms(), extra.getKeysIDAtoms());
    extra.setKeysIndex(new int[]{3});
    extra.setValueIndex(5);
    assertArrayEquals(new int[]{3}, extra.getKeysIndex());
    assertEquals(5, extra.getValueIndex());
    extra.setCoordinates(1.25,2.5);
    extra.setCoordinates(-3,4);
    assertArrayEquals(new Double[]{1.25,2.5}, extra.getCoordinates().get(0));
    assertArrayEquals(new Double[]{-3.,4.}, extra.getCoordinates().get(1));
    extra.setChemicalSpaceSize(new Integer[]{3,5});
    assertArrayEquals(new Integer[]{3,5}, extra.getChemicalSpaceSizes());
    assertNull(new MoleculeIndexID().getValueID());
    assertNull(f.new MoleculeIndexIDByte().getKeysIDByte());
  }

  private static void compare(MoleculeIndexID ref, MMPFragmenter.MoleculeIndexIDByte bytes) {
    assertEquals(ref.getKeysID().length, bytes.getKeysIDByte().length);
    for (int i=0; i<ref.getKeysID().length; i++)
      assertArrayEquals(ref.getKeysID()[i].getBytes(UTF_8), bytes.getKeysIDByte()[i]);
    assertArrayEquals(ref.getValueID().getBytes(UTF_8), bytes.getValueIDByte());
  }

  @Test
  void byteControl() {
    var f = fragments("CCCCCCCCC");
    for (var row : f.getMoleculeIndexesID(false)) {
      byte[][] keys = Arrays.stream(row.getKeysID()).map(s -> s.getBytes(UTF_8)).toArray(byte[][]::new);
      compare(row, f.new MoleculeIndexIDByte(keys, row.getValueID().getBytes(UTF_8)));
    }
    assertTrue(fragments("CCC").getMoleculeIndexesIDByte(false).isEmpty());
    assertTrue(fragments("O=C=O").getMoleculeIndexesIDByte().isEmpty());
  }

  @Test
  void byteExport() {
    for (String smiles : List.of("CCCCC", "CCCCCCCCC", "c1ccccc1"))
      for (boolean hydrogen : new boolean[]{false,true}) {
        var f = fragments(smiles);
        var rows = f.getMoleculeIndexesID(hydrogen);
        if (rows.isEmpty() || f.getRotBondsIndex().isEmpty())
          assertTrue(f.getMoleculeIndexesIDByte(hydrogen).isEmpty());
        else
          assertThrows(ArrayIndexOutOfBoundsException.class, () -> f.getMoleculeIndexesIDByte(hydrogen));
      }
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> fragments("CCCCC").getMoleculeIndexesIDByte());
  }

  @Test
  void singleCutCounts() {
    var table = new MMPUniqueFragments();
    for (var row : fragments("CCCCC").getMoleculeIndexesID(false)) {
      assertEquals(1, row.getValueIDAtoms());
      assertEquals(0, table.addFragment(row.getValueID()));
      assertEquals(1, table.getFragmentAtoms(row.getValueID()));
      assertEquals(1, table.getUniqueFragmentsCount());
    }
    assertNull(table.getFragmentAtoms("missing"));
  }

  @Test
  void variableSize() {
    var table = new MMPUniqueFragments();
    for (int n = 9; n <= 12; n++)
      for (var row : fragments("C".repeat(n)).getMoleculeIndexesID(false))
        if (row.getKeysID().length == 2) {
          int expected = n - Arrays.stream(row.getKeysIDAtoms()).sum();
          assertEquals(expected, size(row.getValueID(),2));
          assertEquals(expected + 1, row.getValueIDAtoms());
          table.addFragment(row.getValueID());
          assertEquals(expected + 1, table.getFragmentAtoms(row.getValueID()));
        }
    String h = MMPFragmenter.createR1HMoleculeID();
    table.addFragment(h);
    assertEquals(1, table.getFragmentAtoms(h));
  }

  // Read a linear fragment from attachment #1. X denotes chlorine.
  private static String path(String id) {
    var m = decode(id);
    int a = IntStream.range(0, m.getAtoms()).filter(i -> m.getAtomicNo(i)==142).findFirst().orElseThrow();
    int previous = -1;
    StringBuilder out = new StringBuilder();
    while (a != -1) {
      int z = m.getAtomicNo(a);
      if (z < 142) out.append(z == 17 ? "X" : m.getAtomLabel(a));
      int next = -1;
      for (int i=0;i<m.getConnAtoms(a);i++)
        if (m.getConnAtom(a,i) != previous) {
          assertEquals(-1, next);
          next = m.getConnAtom(a,i);
        }
      previous = a;
      a = next;
    }
    return out.toString();
  }

  private static String rejoin(boolean atoms, boolean bonds) {
    var m = parse("FCCCCNCCCCl");
    if (atoms) m.swapAtoms(0,9);
    if (bonds) m.swapBonds(3,5);
    for (var row : new MMPFragmenter(m).getMoleculeIndexesID(false)) {
      if (row.getKeysID().length != 2 || size(row.getValueID(),2) != 2) continue;
      String result = new StringBuilder(path(row.getKeysID()[0])).reverse()
          + path(row.getValueID()) + path(row.getKeysID()[1]);
      return result.startsWith("F") ? result : new StringBuilder(result).reverse().toString();
    }
    throw new AssertionError("missing two-atom linker");
  }

  @Test
  void orientationControl() {
    assertEquals("FCCCCNCCCX", rejoin(false,false));
    assertEquals("FCCCCNCCCX", rejoin(true,true));
  }

  @Test
  void swappedAttachments() {
    assertEquals("FCCCNCCCCX", rejoin(true,false));
    assertEquals("FCCCNCCCCX", rejoin(false,true));
  }
}
