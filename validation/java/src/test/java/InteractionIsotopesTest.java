import static com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.scoring.idoscore.InteractionTerm;
import com.actelion.research.chem.interactions.statistics.InteractionDistanceStatistics;
import com.actelion.research.chem.phesa.MolecularVolume;
import com.actelion.research.chem.phesa.pharmacophore.pp.DonorPoint;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class InteractionIsotopesTest {
  private static final boolean PIN = true;
  private static final int ESTER = 2, ACID = 3, CARBONYL = 264, SINGLE = 392 | 8192;
  private static final int[] LEVELS = {
    Molecule.cHelperRings, Molecule.cHelperCIP, Molecule.cHelperSymmetrySimple
  };

  private static StereoMolecule molecule(String smiles, boolean explicit, int level) {
    var m = new SmilesParser().parseMolecule(smiles);
    if (explicit) ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(level);
    return m;
  }

  private static void check(
      StereoMolecule m, int carbonyl, int other, int firstGroup, int secondGroup) {
    var types = DockingEngine.getReceptorAtomTypes(m);
    var copy = new Molecule3D(m);
    copy.ensureHelperArrays(Molecule.cHelperRings);
    setInteractionTypes(copy);
    for (int i : new int[] {carbonyl, other}) {
      assertEquals(8, m.getAtomicNo(i));
      int expected = i == carbonyl ? (firstGroup << 16) | CARBONYL : (secondGroup << 16) | SINGLE;
      assertEquals(expected, getAtomType(m, i));
      assertEquals(expected, types[i]);
      assertEquals(expected, copy.getInteractionAtomType(i));
    }
  }

  @Test
  void ordinaryControls() {
    for (int level : LEVELS)
      for (boolean explicit : new boolean[] {false, true}) {
        for (String s :
            new String[] {
              "CC(=O)O", "CC(=O)[O-]", "[13CH3]C(=[18O])O", "CC(=O)[18OH]", "CC(=[OH+])O"
            }) check(molecule(s, explicit, level), 2, 3, ACID, ACID);
        for (String s :
            new String[] {
              "CC(=O)OC", "CC(=O)O[13CH3]", "CC(=O)[OH+]C", "CC(=O)OCC", "CC(=O)OC(=O)C"
            }) check(molecule(s, explicit, level), 2, 3, ESTER, ESTER);
        check(molecule("[2H]CC(=O)O", explicit, level), 3, 4, ACID, ACID);
        check(molecule("CC(=O)OC([2H])([2H])[2H]", explicit, level), 2, 3, ESTER, ESTER);
      }
  }

  @Test
  void labelledAcids() {
    for (int level : LEVELS)
      for (boolean explicit : new boolean[] {false, true})
        for (int mass = 1; mass <= 3; mass++) {
          String h = "[" + mass + "H]";
          int group = PIN ? ESTER : ACID;
          var m = molecule("CC(=O)O" + h, explicit, level);
          assertEquals(1, m.getAtomicNo(4));
          assertEquals(mass, m.getAtomMass(4));
          assertEquals(2, m.getConnAtoms(3));
          assertEquals(1, m.getNonHydrogenNeighbourCount(3));
          check(m, 2, 3, ACID, group);
          assertEquals(mass, m.getAtomMass(4));
          assertEquals(1, m.getBondOrder(m.getBond(3, 4)));
          check(molecule(h + "OC(C)=O", explicit, level), 4, 1, ACID, group);
          check(molecule("O=C(O" + h + ")C", explicit, level), 0, 2, ACID, group);
          check(molecule("C(=O)O" + h, explicit, level), 1, 2, ACID, group);
        }
  }

  @Test
  void protonatedEsters() {
    for (int level : LEVELS)
      for (boolean explicit : new boolean[] {false, true}) {
        var m = molecule("CC(=[OH+])OC", explicit, level);
        assertEquals(1, m.getAtomCharge(2));
        assertEquals(explicit ? 2 : 1, m.getAllConnAtoms(2));
        int group = PIN && explicit ? 0 : ESTER;
        check(m, 2, 3, ESTER, group);
        check(molecule("COC(C)=[OH+]", explicit, level), 4, 1, ESTER, group);
        for (int mass = 1; mass <= 3; mass++) {
          var labelled = molecule("CC(=[O+][" + mass + "H])OC", explicit, level);
          check(labelled, 2, 4, PIN ? 0 : ESTER, PIN ? 0 : ESTER);
        }
      }
  }

  @Test
  void substitutionPanel() {
    String[] structures = {
      "C(=O)O",
      "CC(=O)O",
      "O=C(O)C(=O)O",
      "CC(O)C(=O)O",
      "OC(=O)c1ccccc1",
      "OC(=O)c1ccccc1O",
      "NC(CC(=O)O)C(=O)O",
      "CC(=O)[O-]",
      "CC(=O)OC",
      "CC(=O)OCC",
      "CC(=O)OC(=O)C",
      "CC(=[OH+])OC",
      "CC(=[OH+])O",
      "CC(=O)[OH+]C",
      "NC(=O)O",
      "NC(=O)OC",
      "NC(=O)C",
      "CCO",
      "CC(=O)C",
      "C1COC(=O)C1"
    };
    int cases = 0, comparisons = 0;
    for (String s : structures) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      int[] baseline = DockingEngine.getReceptorAtomTypes(m);
      ConformerGenerator.addHydrogenAtoms(m);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (int h = baseline.length; h < m.getAllAtoms(); h++) {
        assertEquals(1, m.getAtomicNo(h));
        int parent = m.getConnAtom(h, 0);
        for (int mass = 1; mass <= 3; mass++) {
          var copy = new StereoMolecule(m);
          copy.setAtomMass(h, mass);
          copy.ensureHelperArrays(Molecule.cHelperCIP);
          cases++;
          for (int j = 0; j < baseline.length; j++) {
            int expected = baseline[j];
            assertEquals(m.getAtomicNo(j), copy.getAtomicNo(j));
            if (PIN) {
              // Record the two protonated arrangements separately from neutral O–H acids.
              if (s.equals("CC(=[OH+])OC") && (j == 3 || (j == 2 && j == parent)))
                expected &= 65535;
              if (j == parent && (baseline[j] >>> 16) == ACID)
                expected = (expected & 65535) | (s.equals("CC(=[OH+])O") ? 0 : ESTER << 16);
            }
            assertEquals(expected, getAtomType(copy, j), s);
            comparisons++;
          }
        }
      }
    }
    assertEquals(318, cases);
    assertEquals(1812, comparisons);
  }

  @Test
  void donorMetadata() {
    for (int mass = 0; mass <= 3; mass++) {
      var m = molecule("CC(=O)O" + (mass == 0 ? "" : "[" + mass + "H]"), true, Molecule.cHelperCIP);
      int code = ((PIN && mass != 0 ? ESTER : ACID) << 16) | SINGLE;
      int hydrogen = m.getConnAtom(3, 0) == 1 ? m.getConnAtom(3, 1) : m.getConnAtom(3, 0);
      assertEquals(1, m.getAtomicNo(hydrogen));
      var oh = m.getAtomCoordinates(3);
      m.getAtomCoordinates(hydrogen).set(oh.x, oh.y - .6 * .97, oh.z + .8 * .97);
      var volume = new MolecularVolume(m);
      int count = 0;
      for (var gaussian : volume.getPPGaussians()) {
        if (!(gaussian.getPharmacophorePoint() instanceof DonorPoint donor)) continue;
        count++;
        assertEquals(3, donor.getAtomIndices()[0]);
        int h = donor.getCenterID();
        assertEquals(hydrogen, h);
        assertEquals(mass, m.getAtomMass(h));
        assertEquals(0, donor.getCenter().distance(m.getAtomCoordinates(h)), 1e-12);
        assertEquals(0, donor.getDirectionality().distance(new Coordinates(0, -.6, .8)), 1e-12);
        assertEquals(code, donor.getInteractionClass());
        assertEquals("d 3 " + h + " " + code, donor.encode());
        assertEquals(code, DonorPoint.fromString(donor.encode(), m).getInteractionClass());
      }
      assertEquals(1, count);
    }
  }

  // Apply a signed axis permutation to the whole conformer, then place the contact atom.
  private static void place(Conformer conf, int atom, Coordinates target, int[] axes, int sign) {
    var m = conf.getMolecule();
    var center = m.getAtomCoordinates(atom);
    for (int i = 0; i < m.getAllAtoms(); i++) {
      var v = m.getAtomCoordinates(i).subC(center);
      double[] x = {v.x, v.y, v.z};
      conf.getCoordinates(i)
          .set(
              target.x + signOf(sign, 0) * x[axes[0]],
              target.y + signOf(sign, 1) * x[axes[1]],
              target.z + signOf(sign, 2) * x[axes[2]]);
    }
  }

  private static int signOf(int mask, int i) {
    return (mask & (1 << i)) == 0 ? 1 : -1;
  }

  @Test
  void radialContact() {
    var db = InteractionDistanceStatistics.getInstance();
    var carbon = new Conformer(molecule("C", true, Molecule.cHelperRings));
    var rec = DockingEngine.getReceptorAtomTypes(carbon.getMolecule());
    assertArrayEquals(new int[] {390}, rec);
    var acid = db.getFunction(390, (ACID << 16) | SINGLE);
    var ester = db.getFunction(390, (ESTER << 16) | SINGLE);
    assertNotSame(acid, ester);
    assertEquals(1039765, acid.getTotalOccurences());
    assertEquals(44866, ester.getTotalOccurences());
    assertTrue(Math.abs(acid.getSpline().value(3.9) - ester.getSpline().value(3.9)) > .4);
    for (int mass = 0; mass <= 3; mass++) {
      var m = molecule("CC(=O)O" + (mass == 0 ? "" : "[" + mass + "H]"), true, Molecule.cHelperCIP);
      var ligand = new Conformer(m);
      var types = DockingEngine.getReceptorAtomTypes(m);
      var term = InteractionTerm.create(carbon, ligand, 0, 3, rec, types);
      assertNotNull(term);
      var potential = PIN && mass != 0 ? ester : acid;
      double r = 3.9, h = 1e-5;
      double derivative =
          (potential.getSpline().value(r + h) - potential.getSpline().value(r - h)) / (2 * h);
      double[] u = {3. / 13, -4. / 13, 12. / 13};
      for (int[] axes :
          new int[][] {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}})
        for (int sign = 0; sign < 8; sign++) {
          double[] unit = new double[3];
          for (int j = 0; j < 3; j++) unit[j] = signOf(sign, j) * u[axes[j]];
          place(carbon, 0, new Coordinates(11, -8, 3), axes, sign);
          place(
              ligand,
              3,
              new Coordinates(11 + r * unit[0], -8 + r * unit[1], 3 + r * unit[2]),
              axes,
              sign);
          double[] grad = new double[3 * m.getAllAtoms()];
          grad[1] = 17;
          assertEquals(potential.getSpline().value(r), term.getFGValue(grad), 1e-12);
          double[] expected = new double[grad.length];
          expected[1] = 17;
          for (int j = 0; j < 3; j++) expected[9 + j] = unit[j] * derivative;
          assertArrayEquals(expected, grad, 1e-7);
        }
    }
  }
}
