import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;

class AtomEditTest {
  private static final boolean PIN = true;

  static StereoMolecule pair(int mass) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(1);
    m.setAtomMass(1, mass);
    m.addBond(0, 1, cBondTypeSingle);
    return m;
  }

  @Test
  void bulkRemoval() {
    for (int level : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP})
      for (boolean binary : new boolean[] {true, false}) {
        var m = pair(0);
        if (binary) m.setAtomCustomLabel(1, new byte[] {65});
        else assertTrue(m.setAtomCustomLabel(1, "tag"));
        m.ensureHelperArrays(level);
        assertEquals(2, m.getAtoms());
        m.removeAtomCustomLabels();
        m.ensureHelperArrays(level);
        assertNull(m.getAtomCustomLabel(1));
        assertEquals(PIN ? 2 : 1, m.getAtoms());
        assertEquals(PIN ? 1 : 0, m.getBonds());
        assertEquals(!PIN, pair(0).getIDCode().equals(m.getIDCode()));
      }
  }

  @Test
  void individualRemoval() {
    for (int mass : new int[] {0, 2, 3}) {
      var m = pair(mass);
      assertTrue(m.setAtomCustomLabel(1, "π"));
      assertFalse(m.setAtomCustomLabel(1, "π"));
      assertArrayEquals("π".getBytes(StandardCharsets.UTF_8), m.getAtomCustomLabelBytes(1));
      m.ensureHelperArrays(cHelperCIP);
      m.setAtomCustomLabel(1, new byte[0]);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(mass == 0 ? 1 : 2, m.getAtoms());
      assertEquals(pair(mass).getIDCode(), m.getIDCode());
      m.setAtomCustomLabel(0, "tag");
      m.removeAtomCustomLabels();
      assertNull(m.getAtomCustomLabel(0));
      assertEquals(mass, m.getAtomMass(1));
    }
  }

  @Test
  void regularSymbol() {
    for (String label : new String[] {"C", "c"})
      for (boolean custom : new boolean[] {true, false}) {
        var m = new StereoMolecule();
        m.addAtom(6);
        m.setAtomMass(0, 13);
        m.setAtomAbnormalValence(0, 3);
        if (custom) m.setAtomCustomLabel(0, "tag");
        assertEquals(custom, m.setAtomCustomLabel(0, label));
        assertNull(m.getAtomCustomLabel(0));
        assertEquals(PIN ? 0 : 13, m.getAtomMass(0));
        assertEquals(PIN ? -1 : 3, m.getAtomAbnormalValence(0));
      }
  }

  @Test
  void customSymbol() {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomMass(0, 13);
    m.setAtomAbnormalValence(0, 3);
    for (String s : new String[] {"O", "]C", "label"}) {
      assertTrue(m.setAtomCustomLabel(0, s));
      assertEquals(s, m.getAtomCustomLabel(0));
      assertTrue(m.setAtomCustomLabel(0, (String) null));
      assertEquals(6, m.getAtomicNo(0));
      assertEquals(13, m.getAtomMass(0));
      assertEquals(3, m.getAtomAbnormalValence(0));
    }
    m.setAtomCustomLabel(0, "?");
    assertEquals(0, m.getAtomicNo(0));
  }

  @Test
  void isotopeInsertion() {
    for (int z : new int[] {151, 152}) {
      var m = new StereoMolecule();
      assertTrue(m.addOrChangeAtom(3, 4, z, 0, -1, 0, null));
      assertEquals(1, m.getAtomicNo(0));
      assertEquals(PIN ? 0 : z - 149, m.getAtomMass(0));
      assertEquals(PIN, m.addOrChangeAtom(3, 4, z, 0, -1, 0, null));
      assertEquals(z - 149, m.getAtomMass(0));
      assertEquals(1, m.getAllAtoms());
    }
  }

  @Test
  void isotopeEditing() {
    for (int z : new int[] {151, 152}) {
      var m = new StereoMolecule();
      int a = m.addAtom(z);
      assertEquals(z - 149, m.getAtomMass(a));
      int b = m.addAtom(6);
      assertTrue(m.changeAtom(b, z, 0, -1, 0));
      assertEquals(m.getAtomMass(a), m.getAtomMass(b));
      assertFalse(m.isNaturalAbundance(b));
    }
    var c = new Molecule();
    assertTrue(c.addOrChangeAtom(5, 6, 6, 13, -1, 0, "test"));
    assertFalse(c.addOrChangeAtom(5, 6, 6, 13, -1, 0, "test"));
    assertEquals(13, c.getAtomMass(0));
    assertEquals("test", c.getAtomCustomLabel(0));
  }

  private static StereoMolecule query(boolean excluded) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomList(0, new int[] {8, 9}, excluded);
    return m;
  }

  private static String matches(StereoMolecule q) {
    StringBuilder hits = new StringBuilder();
    for (String s : new String[] {"C", "N", "O", "F"}) {
      var matcher = new SSSearcher();
      matcher.setMol(q, new SmilesParser().parseMolecule(s));
      if (matcher.isFragmentInMolecule()) hits.append(s);
    }
    return hits.toString();
  }

  private static int[] list(int bits) {
    return java.util.stream.IntStream.range(6, 10)
        .filter(i -> (bits & (1 << (i - 6))) != 0).toArray();
  }

  // Exercise all nonempty lists over C/N/O/F. A single allowed element
  // is an ordinary atom, so it is a destination only.
  private static void replacementSweep() {
    int mismatches = 0, stale = 0, comparisons = 0;
    for (int z = 6; z <= 9; z++)
      for (int prior = 1; prior < 16; prior++)
        for (boolean excluded : new boolean[] {true, false}) {
          if (!excluded && Integer.bitCount(prior) == 1) continue;
          for (int next = 0; next < 16; next++)
            for (boolean exclude : new boolean[] {true, false}) {
              var q = new StereoMolecule();
              q.addAtom(z);
              q.setFragment(true);
              q.setAtomList(0, list(prior), excluded);
              q.getIDCode();
              q.setAtomList(0, next == 0 ? null : list(next), exclude);
              if (!q.getIDCode().equals(new StereoMolecule(q).getIDCode())) stale++;
              for (int i = 0; i < 4; i++) {
                var t = new StereoMolecule();
                t.addAtom(i + 6);
                var search = new SSSearcher();
                search.setMol(q, t);
                boolean allowed = next == 0 ? excluded || z == 6 + i
                    : exclude != ((next & (1 << i)) != 0);
                if (search.isFragmentInMolecule() != allowed) mismatches++;
                comparisons++;
              }
            }
        }
    assertEquals(13312, comparisons);
    assertEquals(PIN ? 3624 : 0, mismatches);
    assertEquals(PIN ? 624 : 0, stale);
  }

  @Test
  void replaceList() {
    replacementSweep();
    var q = query(true);
    assertEquals("CN", matches(q));
    q.setAtomList(0, new int[] {7, 8}, false);
    assertEquals(PIN ? "CF" : "NO", matches(q));
    for (boolean exclude : new boolean[] {false, true}) {
      q = query(exclude);
      q.getIDCode();
      q.setAtomList(0, new int[] {7}, false);
      assertEquals(PIN ? 6 : 7, q.getAtomicNo(0));
      assertEquals(PIN ? (exclude ? "CNOF" : "C") : "N", matches(q));
      assertEquals(!PIN, q.getIDCode().equals(new StereoMolecule(q).getIDCode()));
    }
    q = query(false);
    q.getIDCode();
    q.setAtomList(0, null, false);
    assertNull(q.getAtomList(0));
    assertEquals(!PIN, q.getIDCode().equals(new StereoMolecule(q).getIDCode()));
  }

  @Test
  void initialLists() {
    var q = query(false);
    assertEquals("O,F", q.getAtomListString(0));
    assertEquals("OF", matches(q));
    q.setAtomList(0, new int[] {7, 8}, true);
    assertEquals("CF", matches(q));
    q.setAtomList(0, new int[] {9, 6});
    assertArrayEquals(new int[] {6, 9}, q.getAtomList(0));
    assertEquals("NO", matches(q));
    q = new StereoMolecule();
    q.addAtom(6);
    q.setFragment(true);
    q.setAtomList(0, new int[] {7}, false);
    assertEquals(7, q.getAtomicNo(0));
    assertNull(q.getAtomList(0));
    assertEquals("N", matches(q));
  }
}
