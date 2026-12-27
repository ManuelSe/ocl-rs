import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.MCSFast;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
class FastMcsTest {
  private static final boolean PIN = true;

  private static StereoMolecule chain(String word) {
    var m = new StereoMolecule();
    for (int i = 0; i < word.length(); i++) {
      m.addAtom(word.charAt(i) == 'C' ? 6 : 7);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  // Pentan-3-amine. Bonds 0..3 form the five-carbon path, bond 4 leads to N.
  private static StereoMolecule branched(int rank, boolean reorder) {
    var f = new StereoMolecule();
    for (int i = 0; i < 6; i++) f.addAtom(i == 5 ? 7 : 6);
    var pending = new ArrayList<>(List.of(0, 1, 2, 3, 4));
    while (!pending.isEmpty()) {
      int size = pending.size();
      int b = pending.remove(rank % size);
      rank /= size;
      f.addBond(b == 4 ? 2 : b, b + 1, Molecule.cBondTypeSingle);
    }
    if (reorder) f.swapAtoms(2, 5);
    f.ensureHelperArrays(Molecule.cHelperRings);
    return f;
  }

  private static StereoMolecule read(String text, boolean query) throws Exception {
    StereoMolecule m = new StereoMolecule();
    SmilesParser p = query ? new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMARTS) : new SmilesParser();
    p.setRandomSeed(42);
    p.parse(m, text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void stale() {
    for (boolean all : List.of(false,true)) {
      MCSFast search = new MCSFast();
      search.set(chain("CCCN"), chain("CCC"));
      assertEquals(2, search.getMCS().getBonds());
      assertEquals(2.0/3, search.getScore());
      search.set(chain("CCC"), chain("NN"));
      if (all) assertNull(search.getAllCommonSubstructures());
      else assertNull(search.getMCS());
      assertEquals(PIN ? 1 : 0, search.getScore());

      MCSFast fresh = new MCSFast();
      fresh.set(chain("CCC"), chain("NN"));
      assertNull(fresh.getMCS());
      if (PIN) assertThrows(NullPointerException.class, fresh::getScore);
      else assertEquals(0, fresh.getScore());
    }
  }

  @Test
  void reuse() {
    MCSFast search = new MCSFast();
    for (int i = 0; i < 3; i++) {
      search.set(chain("CCCN"), chain("CCC"));
      assertEquals(2, search.getMCS().getBonds());
      assertEquals(2.0/3, search.getScore());
      search.set(chain("CCCC"), chain("NCN"));
      assertNull(search.getMCS());
      search.set(chain("CCCC"), chain("CCN"));
      assertEquals(1, search.getMCS().getBonds());
      assertEquals(1.0/3, search.getScore());
    }
  }

  // This tree has two three-edge paths ending at N and one four-edge carbon path.
  private static String path(StereoMolecule m) {
    int nitrogens = 0;
    for (int i = 0; i < m.getAtoms(); i++) {
      assertTrue(m.getConnAtoms(i) == 1 || m.getConnAtoms(i) == 2);
      if (m.getAtomicNo(i) == 7) {
        assertEquals(1, m.getConnAtoms(i));
        nitrogens++;
      } else assertEquals(6, m.getAtomicNo(i));
    }
    assertEquals(m.getBonds()+1, m.getAtoms());
    assertTrue(nitrogens <= 1);
    return "C".repeat(m.getAtoms()-nitrogens) + "N".repeat(nitrogens);
  }

  @Test
  void branches() {
    int shortResults = 0;
    for (int rank=0; rank<120; rank++) {
      var c = new MCSFast();
      c.set(chain("CCCCCN"), branched(rank,false));
      var match = c.getMCS();
      assertTrue(match.getBonds() == 4 || match.getBonds() == 3);
      boolean shortPath = match.getBonds() == 3;
      if (shortPath) shortResults++;
      assertEquals(shortPath ? "CCCN" : "CCCCC", path(match));
      assertEquals(match.getBonds()/5.0, c.getScore());
      Set<String> types = new HashSet<>();
      for (var m : c.getAllCommonSubstructures()) types.add(path(m));
      assertEquals(shortPath ? Set.of("CCCN") : Set.of("CCCN","CCCCC"), types);
      assertEquals(match.getBonds(), c.getMCS().getBonds());
    }
    assertEquals(PIN ? 24 : 0, shortResults);
  }

  @Test
  void ringModes() throws Exception {
    for (int mode : List.of(MCSFast.PAR_CLEAVE_RINGS, MCSFast.PAR_KEEP_RINGS,
                            MCSFast.PAR_KEEP_AROMATIC_RINGS)) {
      var c = new MCSFast(mode);
      assertEquals(mode == MCSFast.PAR_KEEP_RINGS, c.isConsiderRings());
      assertEquals(mode == MCSFast.PAR_KEEP_AROMATIC_RINGS, c.isConsiderAromaticRings());
      c.set(chain("CCCC"), read("C1CC1", false));
      if (c.isConsiderRings()) assertNull(c.getMCS());
      else {
        assertEquals("CCC", path(c.getMCS()));
        assertEquals(2.0/3, c.getScore());
      }
      c.set(read("C1CC1",false),read("C1CC1",false));
      assertEquals(3,c.getMCS().getBonds());
      assertEquals(1,c.getScore());
    }
  }

  @Test
  void predicates() throws Exception {
    for (String[] pair : List.of(new String[]{"CCC","[C;R]C"}, new String[]{"CC","[13C]C"},
            new String[]{"CN","[NH3+]C"}, new String[]{"C1CC1","C!@C"})) {
      StereoMolecule target = read(pair[0],false), q = read(pair[1],true);
      var direct = new SSSearcher();
      direct.setMol(q,target);
      assertFalse(direct.isFragmentInMolecule());
      var c = new MCSFast();
      c.set(target,q);
      if (PIN) assertEquals(1,c.getMCS().getBonds());
      else assertNull(c.getMCS());
    }
    var c = new MCSFast();
    c.set(read("C[NH3+]",false),read("[NH3+:2][C:7]",true));
    var match = c.getMCS();
    assertEquals(PIN ? 0 : 1, match.getAtomCharge(0)+match.getAtomCharge(1));
    assertEquals(PIN ? 0 : 9, match.getAtomMapNo(0)+match.getAtomMapNo(1));
  }

  @Test
  void simplePaths() throws Exception {
    for (String[] pair : List.of(new String[]{"CCC","CC"},new String[]{"CCO","OC"},
                                new String[]{"OCN","CN"})) {
      var c = new MCSFast();
      c.set(read(pair[0],false),read(pair[1],true));
      var part = c.getMCS();
      assertEquals(2, part.getAtoms());
      assertEquals(1, part.getBondOrder(0));
      assertEquals(.5, c.getScore());
    }
  }
}
