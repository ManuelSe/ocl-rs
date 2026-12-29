import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MarkushQuerySelectionTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(811);
    return parser.parseMolecule(s);
  }

  private static StereoMolecule choice(int z) {
    var part = new StereoMolecule();
    part.addBond(part.addAtom(0), part.addAtom(z), Molecule.cBondTypeSingle);
    part.setAtomX(1, 1.5);
    return part;
  }

  private static StereoMolecule[] results(boolean fragment, boolean reverse) throws Exception {
    var core = mol("CC=O");
    core.addBond(1, core.addAtom(142), Molecule.cBondTypeSingle);
    core.setFragment(fragment);
    var query = choice(7);
    query.setAtomList(1, new int[] {7, 8});
    query.setAtomQueryFeature(1, Molecule.cAtomQFNoMoreNeighbours, true);
    var plain = choice(17);
    var both = new StereoMolecule();
    both.addMolecule(reverse ? plain : query);
    both.addMolecule(reverse ? query : plain);
    var lib = new MarkushStructure();
    lib.addCore(core);
    lib.addRGroup(both);
    assertNull(lib.validate());
    var a = lib.getNextEnumeration();
    var b = lib.getNextEnumeration();
    assertNull(lib.getNextEnumeration());
    assertEquals(fragment, core.isFragment());
    return reverse ? new StereoMolecule[] {b, a} : new StereoMolecule[] {a, b};
  }

  @Test
  void ordinarySibling() throws Exception {
    for (boolean reverse : List.of(false, true)) {
      var cl = results(false, reverse)[1];
      assertFalse(cl.isFragment());
      assertEquals(3, cl.getImplicitHydrogens());
      assertEquals(mol("CC(=O)Cl").getIDCode(), cl.getIDCode());
      assertTrue(results(true, reverse)[1].isFragment());
    }
  }

  @Test
  void terminalHeteroatom() throws Exception {
    for (boolean reverse : List.of(false, true))
      for (boolean fragment : List.of(false, true)) {
        var q = results(fragment, reverse)[0];
        boolean lost = PIN && !fragment;
        assertEquals(!lost, q.isFragment());
        q.setFragment(true);
        for (String target :
            List.of("CC(=O)N", "CC(=O)O", "CC(=O)NC", "CC(=O)OC", "O=C1NCC1", "CC(C)=O")) {
          var search = new SSSearcher();
          search.setFragment(q);
          search.setMolecule(mol(target));
          boolean expected =
              (lost ? Set.of("CC(=O)N", "CC(=O)NC", "O=C1NCC1") : Set.of("CC(=O)N", "CC(=O)O"))
                  .contains(target);
          assertEquals(expected, search.isFragmentInMolecule(), target);
        }
      }
  }
}
