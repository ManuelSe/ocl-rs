import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.MMFF94;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Bond;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffFiveRingTest {
  private static final boolean PIN = true;
  private static final Tables STANDARD = Tables.newMMFF94(MMFF94);

  private static MMFFMolecule prepare(StereoMolecule m) throws Exception {
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  private static void sums(MMFFMolecule m, int net) {
    assertEquals(net, Arrays.stream(Charge.getFormalCharges(m)).sum(), 1e-12);
    assertEquals(net, Arrays.stream(Charge.getCharges(STANDARD, m)).sum(), 1e-10);
  }

  @Test
  void fused() throws Exception {
    // The ten perimeter atoms each have one double bond. None has a formal charge.
    int[] sites = {0, 1, 2, 4, 5, 6, 7, 8};
    for (int mask = 0; mask < 256; mask++) {
      for (int phase = 0; phase < 2; phase++) {
        var graph = new StereoMolecule();
        for (int i = 0; i < 10; i++) graph.addAtom(6);
        for (int i = 0; i < sites.length; i++)
          if ((mask & (1 << i)) != 0) graph.setAtomicNo(sites[i], 7);
        for (int i = 0; i < 10; i++)
          graph.addBond(
              i,
              (i + 1) % 10,
              ((i + phase) % 2 == 0) ? Molecule.cBondTypeSingle : Molecule.cBondTypeDouble);
        graph.addBond(3, 9, Molecule.cBondTypeSingle);
        var m = prepare(graph);
        for (int i = 0; i < m.getAllAtoms(); i++) assertEquals(0, m.getAtomCharge(i));
        int n5 = 0, n7 = 0;
        for (int r = 0; r < m.getRingSet().getSize(); r++) {
          int size = m.getRingSet().getRingSize(r);
          if (size == 5) n5++;
          else if (size == 7) n7++;
          else fail("unexpected ring");
          assertTrue(m.getRingSet().isAromatic(r));
          assertEquals(PIN, m.ringIsMMFFAromatic(r));
        }
        assertEquals(1, n5);
        assertEquals(1, n7);
        if (mask == 0) {
          // Non-junction C-C single bond between two sp2 carbons of the larger ring.
          int bond = m.getBond(4 + phase, 5 + phase);
          assertEquals(1, m.getBondOrder(bond));
          assertEquals(PIN ? 0 : 1, Bond.getType(STANDARD, m, bond));
        }
        // Only the three non-junction sites on the five-ring can acquire N5M.
        sums(m, PIN && (mask & 7) != 0 ? -1 : 0);
      }
    }
  }

  @Test
  void donors() throws Exception {
    for (String s : List.of("c1cc[n-]n1", "c1cc[nH]n1", "c1ccoc1", "c1ccsc1", "c1ccc2[nH]ccc2c1")) {
      var p = new SmilesParser();
      p.setRandomSeed(5);
      var m = prepare(p.parseMolecule(s));
      int count = 0;
      for (int r = 0; r < m.getRingSet().getSize(); r++) {
        if (m.getRingSet().getRingSize(r) == 5) {
          count++;
          assertTrue(m.ringIsMMFFAromatic(r));
        }
      }
      assertEquals(1, count);
      boolean anion = s.contains("[n-]");
      sums(m, anion ? -1 : 0);
      assertEquals(
          anion ? 2 : 0, Arrays.stream(Charge.getFormalCharges(m)).filter(q -> q == -0.5).count());
    }
  }
}
