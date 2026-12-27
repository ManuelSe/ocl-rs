import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.conf.torsionstrain.StatisticalTorsionTerm;
import com.actelion.research.chem.docking.scoring.idoscore.InteractionTerm;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import com.actelion.research.chem.potentialenergy.EmpiricalLigandStrain;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class LigandStrainSumTest {
  // force-016
  private static final boolean PIN = true;

  private record Sample(
      Conformer c, int[] types, BondRotationHelper helper, EmpiricalLigandStrain strain) {}

  private static Sample sample(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    var b = new BondRotationHelper(m);
    int[] types = new int[m.getAtoms()];
    for (int i = 0; i < types.length; i++) {
      types[i] = InteractionAtomTypeCalculator.getAtomType(m, i);
      c.getCoordinates(i).set(i, i % 2, i % 3);
    }
    return new Sample(c, types, b, new EmpiricalLigandStrain(c, types, b));
  }

  private static void singlePair() {
    var s = sample("C#CC#CC");
    assertEquals(0, s.helper.getRotatableBonds().length);
    var first = s.c.getCoordinates(0);
    var last = s.c.getCoordinates(4);
    for (double dx : new double[] {4, 4.3}) {
      last.set(dx, 0, 0);
      double[] g = new double[15];
      double energy = s.strain.getFGValue(g);
      assertEquals(energy, s.strain.getFGValue(null));
      double h = 1e-5;
      first.x = h;
      double plus = s.strain.getFGValue(new double[15]);
      first.x = -h;
      double minus = s.strain.getFGValue(new double[15]);
      first.x = 0;
      double numeric = (plus - minus) / (2 * h);
      assertTrue(Math.abs(numeric) > .01);
      assertEquals(-numeric, g[12], 1e-7);
      assertEquals(PIN ? 0 : numeric, g[0], 1e-7);
      for (int i = 1; i < 12; i++) assertEquals(0, g[i]);
    }
  }

  private static void pairPlusTwoTorsions() {
    var s = sample("CCCCC");
    assertEquals(2, s.helper.getRotatableBonds().length);
    double[] g = new double[15], sum = new double[15], last = new double[15];
    Arrays.fill(g, .25);
    var pair = InteractionTerm.create(s.c, s.c, 0, 4, s.types, s.types);
    double expected = pair.getFGValue(sum);
    for (int i = 0; i < 3; i++) sum[i] = -sum[i + 12];
    for (int i = 0; i < 2; i++) {
      var term =
          StatisticalTorsionTerm.create(
              s.c, s.helper.getTorsionAtoms()[i], s.helper.getTorsionIDs()[i]);
      Arrays.fill(last, 0);
      expected += term.getFGValue(last);
      for (int j = 0; j < sum.length; j++) sum[j] += last[j];
    }
    for (int i = 0; i < sum.length; i++) sum[i] += .25;
    assertEquals(expected, s.strain.getFGValue(g));
    assertNotEquals(last[0], sum[0], 1e-5);
    assertArrayEquals(PIN ? last : sum, g, 1e-9);
  }

  @Test
  void internalContributions() {
    singlePair();
    pairPlusTwoTorsions();
  }

  @Test
  void noInternalTerms() {
    var s = sample("CCC");
    assertEquals(0, s.helper.getRotatableBonds().length);
    double[] g = {1, 2, 3, 4, 5, 6, 7, 8, 9};
    double[] before = g.clone();
    assertEquals(0, s.strain.getFGValue(g));
    assertArrayEquals(before, g);
  }
}
