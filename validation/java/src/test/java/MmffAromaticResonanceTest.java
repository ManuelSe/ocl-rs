import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffAromaticResonanceTest {
  // mmffparam-003
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);
  // Oxygen first. The localized N=N bond goes to site 2, then site 5.
  private static final List<String> FORMS =
      List.of(
          "[O-][n+]1ncc[n-]1", "[O-][n+]1[n-]ccn1",
          "[O-][N+]1=NC=C[N-]1", "[O-][N+]1[N-]C=CN=1");
  private static final double AROMATIC = 6 * .3 * Math.sqrt(2 * 2);

  private static MMFFMolecule molecule(String s) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(5);
    var m = parser.parseMolecule(s);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  @Test
  void ringIdentity() throws Exception {
    String id = molecule(FORMS.get(0)).getIDCode();
    for (String variant : VARIANTS) {
      var tables = Tables.newMMFF94(variant);
      for (int f = 0; f < FORMS.size(); f++) {
        var m = molecule(FORMS.get(f));
        assertEquals(id, m.getIDCode());
        assertEquals(8, m.getAllAtoms());
        assertEquals(1, m.getRingSet().getSize());
        assertTrue(m.ringIsMMFFAromatic(0));
        int[] types = {32, 82, 76, 78, 78, 76, 5, 5};
        for (int i = 0; i < 8; i++) assertEquals(types[i], m.getAtomType(i));
        for (int site : new int[] {2, 5}) {
          int bond = m.getBond(1, site);
          assertTrue(m.isAromaticBond(bond));
          boolean doubled = site == (f % 2 == 0 ? 2 : 5);
          assertEquals(doubled ? 2 : 1, m.getBondOrder(bond));
          assertEquals(doubled ? 0 : -1, m.getAtomCharge(site));
        }
        // Charge delocalization is common to both encodings and all variants.
        assertArrayEquals(new double[] {0, 0, -.5, 0, 0, -.5, 0, 0}, Charge.getFormalCharges(m));
        assertArrayEquals(
            new double[] {-.633, 1.321, -1.119, .125, .125, -1.119, .15, .15},
            Charge.getCharges(tables, m),
            1e-14);
      }
    }
  }

  @Test
  void parameterControls() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      assertFalse(t.atom.arom(76));
      assertTrue(t.atom.arom(82));
      assertEquals(2, t.atom.val(76));
      assertEquals(4, t.atom.val(82));
      assertEquals(1, t.atom.pilp(76));
      assertEquals(0, t.atom.pilp(82));
      assertEquals(0, t.atom.mltb(76));
      assertEquals(1, t.atom.mltb(82));
      // The Merck MMFF94 and MMFF94s files mark all four of these rows E94.
      for (int[] pair : new int[][] {{76, 76}, {76, 78}, {59, 82}, {65, 82}}) {
        int row = t.torsion.index(0, pair[0], pair[1], 0, 0);
        assertTrue(row >= 0);
        var k = t.torsion.get(row);
        assertEquals(0, k.v1);
        assertEquals(pair[0] == 65 ? 6 : 3.6, k.v2);
        assertEquals(0, k.v3);
      }
      // 65/82 uses its explicit row even though Rule B would yield 3.
      var control = molecule("[nH]1cc[n+]([O-])n1");
      assertEquals(82, control.getAtomType(3));
      assertEquals(65, control.getAtomType(5));
      assertEquals(6, new TorsionAngle(t, control, 2, 3, 5, 0).v2);
      // Both flags are set for 82/39. The 4/3 valence pair halves beta.
      var donor = molecule("c1[n+]([O-])[nH]cc1");
      assertEquals(39, donor.getAtomType(3));
      assertEquals(3 * .3 * 2, new TorsionAngle(t, donor, 0, 1, 3, 4).v2, 2e-14);
    }
  }

  private static double barrier(boolean doubled) {
    // Observed Rule C for the double bond and Rule G for the single bond.
    return PIN ? 6 * (doubled ? .4 : .15) * 2 : AROMATIC;
  }

  private static void check(TorsionAngle term, double v) {
    assertEquals(0, term.v1);
    assertEquals(v, term.v2, 2e-14);
    assertEquals(0, term.v3);
  }

  @Test
  void pairedTorsions() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (int f = 0; f < FORMS.size(); f++) {
        var m = molecule(FORMS.get(f));
        var terms = TorsionAngle.findIn(t, m);
        for (int j : new int[] {2, 5}) {
          int end = j == 2 ? 3 : 4;
          double v = barrier(j == (f % 2 == 0 ? 2 : 5));
          for (int start : new int[] {0, 7 - j}) {
            check(new TorsionAngle(t, m, start, 1, j, end), v);
            check(new TorsionAngle(t, m, end, j, 1, start), v);
            int n = 0;
            for (var term : terms) {
              if ((term.a1 == start && term.a2 == 1 && term.a3 == j && term.a4 == end)
                  || (term.a1 == end && term.a2 == j && term.a3 == 1 && term.a4 == start)) {
                check(term, v);
                n++;
              }
            }
            assertEquals(1, n);
          }
        }
      }
    }
  }

  @Test
  void fiveMemberedRings() throws Exception {
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      int single = 0, doubled = 0, other = 0;
      for (int oxide = 1; oxide < 5; oxide++)
        for (int mask = 0; mask < 8; mask++) {
          // Site 0 supplies the lone pair. The four following sites pair as 1=2 and 3=4.
          var s = new StringBuilder("[n-]1");
          int[] at = new int[5], type = {76, 0, 0, 0, 0};
          int bit = 1;
          for (int i = 1; i < 5; i++) {
            at[i] = i + (i > oxide ? 1 : 0);
            if (i == oxide) {
              s.append("[n+]([O-])");
              type[i] = 82;
            } else {
              boolean carbon = (mask & bit) == 0;
              s.append(carbon ? 'c' : 'n');
              type[i] = carbon ? 78 : 76;
              bit *= 2;
            }
          }
          var m = molecule(s.append('1').toString());
          for (int b = 0; b < 5; b++) {
            int k = (b + 1) % 5;
            assertEquals(type[b], m.getAtomType(at[b]));
            int lo = Math.min(type[b], type[k]), hi = Math.max(type[b], type[k]);
            boolean two = b == 1 || b == 3;
            int bond = m.getBond(at[b], at[k]);
            assertTrue(m.isAromaticBond(bond));
            assertEquals(two ? 2 : 1, m.getBondOrder(bond));
            double expected;
            if (lo == 76 && hi == 82) {
              if (two) doubled++;
              else single++;
              expected = barrier(two);
            } else {
              other++;
              // 76/76, 76/78 and 78/78 have explicit rows. 78/82 uses Rule B.
              expected = lo == 76 ? 3.6 : hi == 78 ? 7 : 6;
            }
            int first = at[(b + 4) % 5], last = at[(b + 2) % 5];
            check(new TorsionAngle(t, m, first, at[b], at[k], last), expected);
            check(new TorsionAngle(t, m, last, at[k], at[b], first), expected);
          }
        }
      assertArrayEquals(new int[] {24, 16, 120}, new int[] {single, doubled, other});
    }
  }

  private static final double[][] XYZ = {
    {0, 2.39, .15}, {0, 1.1, 0}, {1.075, .345, 0}, {.675, -.938, .2},
    {-.675, -.938, 0}, {-1.075, .345, 0}, {1.31, -1.82, .26}, {-1.31, -1.82, 0}
  };

  // The central axes lie in xy. In the transverse plane each end is described by
  // its signed in-plane distance from the axis and its z coordinate.
  private static double transverse(int site, int j) {
    double dx = XYZ[j][0], dy = XYZ[j][1] - XYZ[1][1];
    return (dx * (XYZ[site][1] - XYZ[1][1]) - dy * XYZ[site][0]) / Math.hypot(dx, dy);
  }

  @Test
  void fixedGeometry() throws Exception {
    for (String variant : VARIANTS) {
      initialize(variant);
      for (int f = 0; f < FORMS.size(); f++) {
        var m = molecule(FORMS.get(f));
        for (int i = 0; i < 8; i++) {
          if (i >= 6) assertEquals(i - 3, m.getConnAtom(i, 0));
          m.getAtomCoordinates(i).set(XYZ[i][0], XYZ[i][1], XYZ[i][2]);
        }
        // RDKit 2025.09.3 MMFF94 and MMFF94s, identical for these types.
        double energy = 3.981107129815406, slope = 29.955210538372313;
        for (int j : new int[] {2, 5})
          for (int start : new int[] {0, 7 - j}) {
            int end = j == 2 ? 3 : 4;
            double delta = barrier(j == (f % 2 == 0 ? 2 : 5)) - AROMATIC;
            double a = transverse(start, j),
                b = XYZ[start][2],
                x = transverse(end, j),
                z = XYZ[end][2];
            double det = a * z - b * x, den = (a * a + b * b) * (x * x + z * z);
            // delta * sin(phi)^2 and its derivative with respect to z of atom 3.
            energy += delta * det * det / den;
            if (end == 3) slope += 2 * delta * det * (a - det * z / (x * x + z * z)) / den;
          }
        var field = new ForceFieldMMFF94(m, variant);
        assertEquals(energy, field.getTotalEnergy(), 1e-11);
        double[] p = field.getCurrentPositions();
        double h = 1e-5;
        p[11] = XYZ[3][2] + h;
        double high = field.getTotalEnergy(p);
        p[11] = XYZ[3][2] - h;
        double low = field.getTotalEnergy(p);
        assertEquals(slope, (high - low) / (2 * h), 2e-8);
      }
    }
  }
}
