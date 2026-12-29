import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.sar.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ScaffoldExitTest {
  private static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(41);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static StereoMolecule query() {
    var q = mol("FC(Cl)Br");
    q.setFragment(true);
    q.ensureHelperArrays(Molecule.cHelperCIP);
    return q;
  }

  private static class Group extends SARScaffoldGroup {
    Group() {
      super(query());
    }
  }

  @Test
  void positions() {
    int[] queryToCore = {3, 2, 1, 0};
    for (boolean direct : new boolean[] {true, false}) {
      var v = new ExitVector(direct ? 1 : 2, direct, 0, -1);
      assertEquals(direct ? 1 : -1, v.getQueryAtom());
      assertEquals(2, v.getCoreAtom(direct ? queryToCore : null));
      assertEquals(-1, v.getTopicity());
      assertFalse(v.substituentVaries());
      assertNull(v.getConstantSubstituent());
      assertEquals(0, v.getRGroupNo());
      v.setRGroupNo(13);
      assertEquals(13, v.getRGroupNo());
    }
  }

  private static int[] mapping(StereoMolecule source, StereoMolecule dest) {
    // All elements are distinct. A substitution atom has no counterpart on the core.
    int[] map = new int[source.getAtoms()];
    Arrays.fill(map, -1);
    for (int i = 0; i < map.length; i++)
      for (int j = 0; j < dest.getAtoms(); j++)
        if (source.getAtomicNo(i) == dest.getAtomicNo(j)) map[i] = j;
    return map;
  }

  @Test
  void constantIodide() {
    var q = query();
    var c = new CoreBasedSARAnalyzer(q, 2);
    assertEquals(1, c.setMolecule(mol("FC(Cl)(Br)I"), 0));
    assertEquals(1, c.setMolecule(mol("IC(Br)(Cl)F"), 1));
    assertTrue(c.analyze(1));
    var s = c.getMoleculeData(0).getScaffold();
    assertSame(s, c.getMoleculeData(1).getScaffold());
    assertEquals(0, s.getRGroupCount());
    assertEquals(1, s.getExitVectorCount());
    var v = s.getExitVector(0);
    var core = s.getCoreStructure();
    assertEquals(6, core.getAtomicNo(v.getCoreAtom(mapping(q, core))));
    assertEquals(-1, v.getTopicity());
    assertFalse(v.substituentVaries());
    var substituent = new IDCodeParser(false).getCompactMolecule(v.getConstantSubstituent());
    assertEquals(2, substituent.getAllAtoms());
    assertEquals(Set.of(0, 53), Set.of(substituent.getAtomicNo(0), substituent.getAtomicNo(1)));
    assertEquals(mol("IC(Br)(Cl)F").getIDCode(), s.getIDCodeWithRGroups());
    var detached = new Group();
    detached.addScaffold(s);
    assertEquals(List.of(s), detached.getScaffoldList());
    assertNotSame(c.getScaffoldGroup().getScaffoldList(), detached.getScaffoldList());
    for (String t : List.of("FC(Cl)(Br)I", "IC(Br)(Cl)F", "FC(Cl)Br")) {
      var m = mol(t);
      int exit = s.getExitVectorAtom(m, mapping(core, m), mapping(m, core), 0);
      assertEquals(t.startsWith("I") ? 0 : t.endsWith("I") ? 4 : -1, exit);
    }
  }
}
