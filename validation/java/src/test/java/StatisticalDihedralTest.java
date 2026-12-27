import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.conf.torsionstrain.*;
import com.actelion.research.chem.interactions.SplineFunction;
import org.junit.jupiter.api.Test;

class StatisticalDihedralTest {
  // force-015
  private static final boolean PIN = true;

  private record Sample(
      Conformer c, StatisticalTorsionTerm term, SplineFunction spline, int[] atoms) {
    double energy() {
      return term.getFGValue(new double[3 * c.getMolecule().getAllAtoms()]);
    }
  }

  private static Sample sample(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var b = new BondRotationHelper(m);
    assertEquals(1, b.getRotatableBonds().length);
    var c = new Conformer(m);
    var id = b.getTorsionIDs()[0];
    var atoms = b.getTorsionAtoms()[0];
    var spline = StatisticalTorsionPotential.getInstance().getFunction(id);
    assertNotNull(spline);
    return new Sample(c, StatisticalTorsionTerm.create(c, atoms, id), spline, atoms);
  }

  private static void degreeLookup() {
    var s = sample("CCCC");
    assertArrayEquals(new int[] {0, 1, 2, 3}, s.atoms);
    s.c.getCoordinates(0).set(0, 1, 0);
    s.c.getCoordinates(1).set(0, 0, 0);
    s.c.getCoordinates(2).set(1, 0, 0);
    for (int degree : new int[] {30, 60, 120, 180, 240, 300}) {
      double r = Math.toRadians(degree);
      s.c.getCoordinates(3).set(1, Math.cos(r), -Math.sin(r));
      double[] g = new double[12];
      double actual = s.term.getFGValue(g);
      double[] direct = s.spline.getFGValue(degree);
      double h = 1e-5;
      double numeric =
          (s.spline.getFGValue(degree + h)[0] - s.spline.getFGValue(degree - h)[0]) / (2 * h);
      assertEquals(numeric, direct[1], 1e-8);
      if (PIN) {
        assertNotEquals(direct[0], actual, .01);
        if (degree >= 60) assertTrue(Math.abs(actual) > 100);
      } else {
        assertEquals(direct[0], actual, 1e-11);
        // A +z displacement of atom 0 increases the torsion by one radian per Å.
        if (degree == 60 || degree == 120) assertEquals(Math.toDegrees(numeric), g[2], 1e-6);
      }
    }
  }

  private static void virtualTranslation() {
    for (String smiles : new String[] {"CC(C)CC", "CC(C)C(C)C"}) {
      var s = sample(smiles);
      int n = s.c.getMolecule().getAtoms();
      assertEquals(-1, s.atoms[0]);
      assertEquals(n == 5 ? 4 : -1, s.atoms[3]);
      s.c.getCoordinates(1).set(0, 0, 0);
      s.c.getCoordinates(3).set(1, 0, 0);
      s.c.getCoordinates(0).set(-.5, -.5, 1);
      s.c.getCoordinates(2).set(-.5, -.5, -1);
      if (n == 5) s.c.getCoordinates(4).set(1.5, 0, -1);
      else {
        s.c.getCoordinates(4).set(1.5, 1, .5);
        s.c.getCoordinates(5).set(1.5, -1, .5);
      }
      // Rear pairs project to (0,-1,0) and (0,0,1) in total.
      double initial = s.energy();
      for (int i = 0; i < n; i++) s.c.getCoordinates(i).add(2, 3, 4);
      double translated = s.energy();
      if (PIN) assertNotEquals(initial, translated, 1);
      else {
        assertEquals(s.spline.getFGValue(90)[0], initial, 1e-11);
        assertEquals(initial, translated, 1e-11);
      }
    }
  }

  @Test
  void angularInputs() {
    degreeLookup();
    virtualTranslation();
  }

  @Test
  void realSitesTranslate() {
    var s = sample("CCCC");
    for (int i = 0; i < 4; i++) s.c.getCoordinates(i).set(i, i % 2, i % 3);
    double before = s.energy();
    assertTrue(Double.isFinite(before));
    for (int i = 0; i < 4; i++) s.c.getCoordinates(i).add(2, 3, 4);
    assertEquals(before, s.energy());
    assertNull(StatisticalTorsionTerm.create(s.c, s.atoms, "no-such-torsion"));
  }
}
