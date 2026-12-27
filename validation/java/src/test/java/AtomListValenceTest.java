import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.sar.*;
import org.junit.jupiter.api.Test;

class AtomListValenceTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String smiles) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(13);
    return p.parseMolecule(smiles);
  }

  private static StereoMolecule query(int placeholder, int... elements) {
    StereoMolecule m = parse("OF");
    m.ensureHelperArrays(cHelperCIP);
    m.setAtomicNo(0, placeholder);
    m.setAtomList(0, elements, false);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void inclusionLists() {
    // One single bond to F consumes one valence unit. Each pair admits the larger capacity.
    int[] slots = {3, 2, 1, 0};
    for (int z = 6; z <= 9; z++)
      for (int a = 6; a <= 8; a++)
        for (int b = a + 1; b <= 9; b++) {
          StereoMolecule m = query(z, a, b);
          int expected = PIN ? slots[z - 6] : Math.max(slots[a - 6], slots[b - 6]);
          assertEquals(expected, m.getLowestFreeValence(0));
          m.setAtomList(0, new int[] {b, a});
          m.ensureHelperArrays(cHelperNeighbours);
          assertArrayEquals(new int[] {a, b}, m.getAtomList(0));
          assertEquals(expected, m.getLowestFreeValence(0));
          m.ensureHelperArrays(cHelperCIP);
          assertEquals(expected, new StereoMolecule(m).getLowestFreeValence(0));
        }
  }

  @Test
  void candidateCharge() {
    StereoMolecule m = query(6, 7, 8);
    for (int q : new int[] {1, -1, 0}) {
      m.setAtomCharge(0, q);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals((PIN ? 3 : 2) + q, m.getLowestFreeValence(0));
    }
    m.setAtomRadical(0, cAtomRadicalStateD);
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(PIN ? 2 : 1, m.getLowestFreeValence(0));
  }

  @Test
  void nextValence() {
    // P starts at 3, S at 2. If occupied exceeds either, use 5 for P or 4 for S.
    int[] slots = {2, 1, 1, 1};
    StereoMolecule m = query(6, 15, 16);
    for (int used = 1; used <= 4; used++) {
      if (used > 1) m.addBond(0, m.addAtom(9), cBondTypeSingle);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(used, m.getOccupiedValence(0));
      assertEquals(PIN ? 4 - used : slots[used - 1], m.getLowestFreeValence(0));
    }
  }

  @Test
  void ordinaryAtomsAndOverrides() {
    for (int z = 6; z <= 9; z++) {
      StereoMolecule m = query(z, 7, 8);
      m.setAtomAbnormalValence(0, 4);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(3, m.getLowestFreeValence(0));
      m.setAtomAbnormalValence(0, -1);
      m.setAtomList(0, null);
      m.ensureHelperArrays(cHelperNeighbours);
      assertEquals(9 - z, m.getLowestFreeValence(0));
    }
  }

  @Test
  void exclusionConvention() {
    // Compatibility observation only. Excluded elements are not the set of alternatives.
    for (int z : new int[] {6, 7}) {
      StereoMolecule m = parse("CF");
      m.setAtomicNo(0, z);
      m.setAtomList(0, new int[] {8, 9}, true);
      m.ensureHelperArrays(cHelperNeighbours);
      assertNotEquals(0, m.getAtomQueryFeatures(0) & cAtomQFAny);
      assertEquals(9 - z, m.getLowestFreeValence(0));
    }
  }

  private static SARScaffold analyze(StereoMolecule m, String a, String b) {
    CoreBasedSARAnalyzer c = new CoreBasedSARAnalyzer(m, 2);
    assertEquals(1, c.setMolecule(parse(a), 0));
    assertEquals(1, c.setMolecule(parse(b), 1));
    assertTrue(c.analyze(1));
    assertEquals(1, c.getScaffoldGroup().getScaffoldList().size());
    return c.getScaffoldGroup().getScaffoldList().get(0);
  }

  @Test
  void varyingHalogen() {
    // Record SAR's historical structural convention separately. O misses the variation.
    for (int z : new int[] {6, 8}) {
      SARScaffold s = analyze(query(z, 6, 8), "FC(Cl)Br", "FC(Cl)I");
      assertEquals(z == 8 ? 1 : 3, s.getExitVectorCount());
      assertEquals(z == 8 ? 0 : 1, s.getRGroupCount());
    }
  }

  @Test
  void fixedBranches() {
    for (int z : new int[] {6, 7, 8, 9}) {
      for (String s : new String[] {"FC", "FC(C)C", "FC(C)(C)C", "FC(Cl)(Cl)Br", "FC1CCCCC1"})
        assertEquals(0, analyze(query(z, 6, 8), s, s).getRGroupCount());
      assertEquals(0, analyze(query(z, 6, 8), "FC(C)C", "CC(C)F").getRGroupCount());
    }
  }

  @Test
  void chargedAndExpandedMatches() {
    assertEquals(1, analyze(query(6, 7, 8), "F[N+](C)(Cl)O", "F[N+](C)(Cl)N").getRGroupCount());
    assertEquals(1, analyze(query(6, 8, 15), "FP(C)(=O)O", "FP(C)(=O)N").getRGroupCount());
    assertEquals(1, analyze(query(6, 8, 16), "FS(C)(=O)=O", "FS(N)(=O)=O").getRGroupCount());
  }

  @Test
  void structuralCompatibility() {
    StereoMolecule aromatic = parse("c1ccccc1");
    aromatic.setAtomList(0, new int[] {8, 16}, false);
    String id = new Canonizer(aromatic).getIDCode();
    assertEquals(id, new Canonizer(new IDCodeParser().getCompactMolecule(id)).getIDCode());
    StereoMolecule stereo = parse("F[C@H](Cl)Br");
    stereo.ensureHelperArrays(cHelperCIP);
    for (int a : new int[] {0, 3}) {
      stereo.setAtomicNo(a, 6);
      stereo.setAtomList(a, new int[] {9, 17}, false);
    }
    stereo.ensureHelperArrays(cHelperCIP);
    // Historical rank tie behaviour for a symmetric query with equivalent terminal lists.
    assertNotEquals(
        new Canonizer(stereo).getIDCode(),
        new Canonizer(stereo, Canonizer.TIE_BREAK_FREE_VALENCE_ATOMS).getIDCode());
  }
}
