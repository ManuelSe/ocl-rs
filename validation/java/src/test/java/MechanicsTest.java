import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MechanicsTest {
  static ForceFieldMMFF94 field(String smiles) throws Exception {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    var c =
        new ConformerGenerator(42, null, false)
            .getOneConformer(new SmilesParser().parseMolecule(smiles));
    assertNotNull(c);
    var f = new ForceFieldMMFF94(c.toMolecule(), ForceFieldMMFF94.MMFF94);
    assertEquals(f.size() * 3, f.getCurrentPositions().length);
    return f;
  }

  static void derivative(EnergyTerm term, double[] p) {
    double[] g = new double[p.length];
    term.getGradient(p, g);
    for (double h : new double[] {1e-5, 1e-6})
      for (int i = 0; i < p.length; i++) {
        double save = p[i];
        p[i] = save + h;
        double high = term.getEnergy(p);
        p[i] = save - h;
        double low = term.getEnergy(p);
        p[i] = save;
        double numeric = (high - low) / (2 * h);
        assertTrue(Double.isFinite(numeric));
        assertEquals(
            numeric,
            g[i],
            2e-5 * (1 + Math.abs(numeric)),
            term.getClass().getSimpleName() + " coordinate " + i);
      }
  }

  @Test
  void individualEnergyTerms() throws Exception {
    var f = field("CC(=O)O");
    var m = f.getMMFFMolecule();
    var t = ForceFieldMMFF94.table(ForceFieldMMFF94.MMFF94);
    var sep = new Separation(m);
    var terms =
        List.of(
            BondStretch.findIn(t, m),
            AngleBend.findIn(t, m),
            StretchBend.findIn(t, m),
            TorsionAngle.findIn(t, m),
            OutOfPlane.findIn(t, m),
            Electrostatic.findIn(t, m, sep),
            VanDerWaals.findIn(t, m, sep, 100));
    var p = new double[f.size() * 3];
    f.getState(p);
    for (int i = 0; i < p.length; i++) p[i] += 0.03 * Math.sin(i);
    double sum = 0;
    for (List<? extends EnergyTerm> group : terms) {
      assertFalse(group.isEmpty());
      for (EnergyTerm term : group) {
        sum += term.getEnergy(p);
        derivative(term, p);
      }
    }
    assertEquals(sum, f.getTotalEnergy(p), 1e-9);
    var q = p.clone();
    for (int i = 0; i < q.length; i += 3) {
      q[i] = -p[i + 1] + 2;
      q[i + 1] = p[i] + 3;
      q[i + 2] = p[i + 2] - 4;
    }
    assertEquals(sum, f.getTotalEnergy(q), 1e-8);
    q[0] += 0.2;
    assertNotEquals(sum, f.getTotalEnergy(q), 1e-4);
  }

  @Test
  void methaneParametersAndConstrainedMinimum() throws Exception {
    var f = field("C");
    var m = f.getMMFFMolecule();
    assertEquals(5, f.size());
    assertEquals(1, m.getAtomType(0));
    var t = ForceFieldMMFF94.table(ForceFieldMMFF94.MMFF94);
    var bonds = BondStretch.findIn(t, m);
    assertEquals(4, bonds.size());
    assertEquals(6, AngleBend.findIn(t, m).size());
    for (var b : bonds) {
      assertEquals(5, m.getAtomType(b.a2));
      assertTrue(b.kb > 0 && b.r0 > 1 && b.r0 < 1.2);
      var p = new double[15];
      p[3 * b.a2] = b.r0;
      assertEquals(0, b.getEnergy(p), 1e-12);
      p[3 * b.a2] += 0.1;
      assertTrue(b.getEnergy(p) > 0);
    }
    var pos = f.getCurrentPositions();
    pos[3] += 0.12;
    f.setState(pos);
    double start = f.getTotalEnergy();
    f.setFixedAtoms(new int[] {0});
    assertEquals(0, f.minimise(1000, 1e-5, 1e-8));
    assertTrue(f.getTotalEnergy() < start);
    assertArrayEquals(Arrays.copyOf(pos, 3), Arrays.copyOf(f.getCurrentPositions(), 3), 1e-12);
  }
}
