import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.Mutation.MUTATION_DELETE_SUBSTITUENT;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class MutatorStereoTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String smiles) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(23);
    return p.parseMolecule(smiles);
  }

  private static StereoMolecule removeSideChain(String source, int level, int choice) {
    StereoMolecule m = parse(source);
    if (level != 0) m.ensureHelperArrays(level);
    Mutator u = new Mutator((String) null);
    var proposals = u.generateMutationList(m, MUTATION_DELETE_SUBSTITUENT, false);
    assertEquals(2, proposals.size());
    u.performMutation(m, proposals.get(choice));
    return m;
  }

  private static void checkLostCenters(StereoMolecule p, int n, String expected) throws Exception {
    assertEquals(n, p.getAtoms());
    if (PIN) {
      Exception e = assertThrows(Exception.class, p::validate);
      assertEquals(StereoMolecule.VALIDATION_ERROR_OVER_UNDER_SPECIFIED, e.getMessage());
    } else p.validate();
    int flagged = 0;
    for (int atom = 0; atom < p.getAtoms(); atom++) {
      assertEquals(cAtomParityNone, p.getAtomParity(atom));
      assertFalse(p.isAtomConfigurationUnknown(atom));
      if (p.getStereoProblem(atom)) flagged++;
    }
    assertEquals(PIN ? 2 : 0, flagged);
    // Recompute from exactly the same atoms, bonds, stereo flags and coordinates.
    p.invalidateHelperArrays(cHelperBitsStereo);
    p.validate();
    for (int atom = 0; atom < p.getAtoms(); atom++) assertFalse(p.getStereoProblem(atom));
    assertEquals(parse(expected).getIDCode(), p.getIDCode());
  }

  @Test
  void lostCenters() throws Exception {
    int[] levels = {
      0,
      cHelperNeighbours,
      cHelperRings,
      cHelperParities,
      cHelperCIP,
      cHelperSymmetryStereoHeterotopicity
    };
    for (int level : levels) {
      for (int choice = 0; choice < 2; choice++) {
        checkLostCenters(
            removeSideChain("CC1CCC(Cl)CC1", level, choice),
            7,
            choice == 0 ? "ClC1CCCCC1" : "CC1CCCCC1");
        checkLostCenters(
            removeSideChain("CC1C(Br)CCC1", level, choice),
            6,
            choice == 0 ? "BrC1CCCC1" : "CC1CCCC1");
      }
    }
  }

  @Test
  void alkeneConfiguration() throws Exception {
    for (String alkene : new String[] {"F/C=C/Cl", "F/C=C\\Cl"}) {
      StereoMolecule p = removeSideChain("CC1CCC(Cl)CC1." + alkene, cHelperCIP, 0);
      String expected = "ClC1CCCCC1." + alkene;
      if (PIN) assertThrows(Exception.class, p::validate);
      else p.validate();
      assertEquals(parse(expected).getIDCode(), p.getIDCode());
      p.invalidateHelperArrays(cHelperBitsStereo);
      p.validate();
      assertEquals(parse(expected).getIDCode(), p.getIDCode());
    }
  }

  @Test
  void sourceMarkers() throws Exception {
    StereoMolecule source = parse("CC1CCC(Cl)CC1");
    source.validate();
    for (int site : new int[] {1, 4}) {
      assertFalse(source.isAtomStereoCenter(site));
      assertTrue(source.isAtomParityPseudo(site));
      assertEquals(cAtomParityUnknown, source.getAtomParity(site));
      assertTrue(source.isAtomConfigurationUnknown(site));
      assertFalse(source.getStereoProblem(site));
    }
    StereoMolecule adjacent = parse("CC1C(Br)CCC1");
    adjacent.validate();
    for (int site : new int[] {1, 2}) {
      assertTrue(adjacent.isAtomStereoCenter(site));
      assertFalse(adjacent.isAtomParityPseudo(site));
      assertEquals(cAtomParityUnknown, adjacent.getAtomParity(site));
      assertTrue(adjacent.isAtomConfigurationUnknown(site));
      assertFalse(adjacent.getStereoProblem(site));
    }
  }

  @Test
  void assignedCenters() throws Exception {
    for (String s : new String[] {"C[C@H]1CC[C@@H](Cl)CC1", "C[C@H]1CC[C@H](Cl)CC1"}) {
      for (int choice = 0; choice < 2; choice++) {
        StereoMolecule p = removeSideChain(s, cHelperCIP, choice);
        p.validate();
        assertEquals(parse(choice == 0 ? "ClC1CCCCC1" : "CC1CCCCC1").getIDCode(), p.getIDCode());
      }
    }
    for (String stereo : new String[] {"F[C@H](Cl)Br", "F[C@@H](Cl)Br"}) {
      StereoMolecule p = removeSideChain("CC1CCC(Cl)CC1." + stereo, cHelperCIP, 0);
      p.validate();
      assertEquals(parse("ClC1CCCCC1." + stereo).getIDCode(), p.getIDCode());
    }
  }

  @Test
  void unrelatedFailure() {
    StereoMolecule p = removeSideChain("CC1CCC(Cl)CC1.C[N+](C)(C)C", cHelperCIP, 0);
    assertEquals("unbalanced atom charge", assertThrows(Exception.class, p::validate).getMessage());
    p.invalidateHelperArrays(cHelperBitsStereo);
    assertEquals("unbalanced atom charge", assertThrows(Exception.class, p::validate).getMessage());
  }
}
