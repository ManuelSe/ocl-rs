import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.CHARGE_NEG_ID;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.CHARGE_POS_ID;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.AtomFunctionAnalyzer;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.descriptor.pharmacophoretree.FeatureCalculator;
import com.actelion.research.chem.descriptor.pharmacophoretree.IonizableGroupDetector2D;
import com.actelion.research.chem.phesa.pharmacophore.IonizableGroupDetector;
import com.actelion.research.chem.phesa.pharmacophore.pp.ChargePoint;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class IonizationAuditTest {
  private static final int[] HELPERS = {
    Molecule.cHelperRings,
    Molecule.cHelperCIP,
    Molecule.cHelperSymmetrySimple,
    Molecule.cHelperSymmetryStereoHeterotopicity
  };

  private static StereoMolecule molecule(String smiles, boolean explicit, int helpers) {
    var m = new SmilesParser().parseMolecule(smiles);
    assertNotNull(m, smiles);
    if (explicit) {
      m.ensureHelperArrays(Molecule.cHelperCIP);
      ConformerGenerator.addHydrogenAtoms(m);
    }
    m.ensureHelperArrays(helpers);
    return m;
  }

  private static void features(StereoMolecule m, Set<Integer> pos, Set<Integer> neg) {
    var detector = new IonizableGroupDetector2D(m);
    detector.detect();
    assertEquals(pos, detector.getPosIonizableAtoms());
    assertEquals(neg, detector.getNegIonizableAtoms());
    var calculator = new FeatureCalculator(m);
    calculator.calculate();
    var matrix = calculator.getAtomFunctionalities();
    assertEquals(m.getAtoms(), matrix.length);
    for (int a = 0; a < m.getAtoms(); a++) {
      assertEquals(pos.contains(a) ? 1 : 0, matrix[a][CHARGE_POS_ID]);
      assertEquals(neg.contains(a) ? 1 : 0, matrix[a][CHARGE_NEG_ID]);
    }
  }

  private static void points(StereoMolecule m, Set<Integer> pos, Set<Integer> neg) {
    var result = new IonizableGroupDetector(m).detect();
    assertEquals(pos.size() + neg.size(), result.size());
    var seen = new HashSet<Integer>();
    for (var p : result) {
      int a = p.getCenterID();
      assertTrue(seen.add(a));
      assertTrue(pos.contains(a) || neg.contains(a));
      assertEquals(pos.contains(a) ? 1 : -1, p.getCharge());
      assertEquals(m.getAtomCoordinates(a), p.getCenter());
    }
  }

  @Test
  void formicAcid() {
    for (int helpers : HELPERS)
      for (String s : List.of("C(=O)O", "C(O)=O", "O=CO", "OC=O", "O=C[O-]", "[O-]C=O")) {
        var m = molecule(s, false, helpers);
        int carbon = s.startsWith("C") ? 0 : 1;
        assertEquals(2, m.getConnAtoms(carbon));
        assertEquals(2, m.getAllConnAtoms(carbon));
        int acid = m.getConnAtom(carbon, m.getConnBondOrder(carbon, 0) == 1 ? 0 : 1);
        assertTrue(AtomFunctionAnalyzer.isAcidicOxygen(m, acid, false));
        var three = new IonizableGroupDetector(m);
        // ionization-001. A third carbon neighbour is read before checking the first two.
        assertThrows(ArrayIndexOutOfBoundsException.class, three::detect);
        if (m.getAtomCharge(acid) == 0) {
          assertThrows(
              ArrayIndexOutOfBoundsException.class, new IonizableGroupDetector2D(m)::detect);
          assertThrows(ArrayIndexOutOfBoundsException.class, new FeatureCalculator(m)::calculate);
        } else features(m, Set.of(), Set.of(acid));
      }
  }

  @Test
  void carboxylControls() {
    for (boolean explicit : List.of(false, true)) {
      for (String s : List.of("CC(=O)O", "OC(C)=O", "CC(O)=O", "O=C(O)C")) {
        var m = molecule(s, explicit, Molecule.cHelperCIP);
        features(m, Set.of(), Set.of(1));
        points(m, Set.of(), Set.of(1));
      }
    }
    for (String s : List.of("O=CO", "OC=O", "O=C[O-]")) {
      var m = molecule(s, true, Molecule.cHelperCIP);
      assertEquals(2, m.getConnAtoms(1));
      assertEquals(3, m.getAllConnAtoms(1));
      features(m, Set.of(), Set.of(s.contains("-") ? 2 : 1));
      points(m, Set.of(), Set.of(1));
    }
  }

  @Test
  void isolatedOxygen() {
    for (int helpers : HELPERS)
      for (String s : List.of("O", "[OH-]", "CN.O", "O.NC")) {
        var m = molecule(s, false, helpers);
        int oxygen = s.startsWith("CN") ? 2 : 0;
        assertEquals(0, m.getAllConnAtoms(oxygen));
        // ionization-002. No heavy atom or hydrogen is present in the neighbour list.
        assertThrows(ArrayIndexOutOfBoundsException.class, new IonizableGroupDetector2D(m)::detect);
        assertThrows(ArrayIndexOutOfBoundsException.class, new FeatureCalculator(m)::calculate);
      }
  }

  @Test
  void oxygenControls() {
    for (String s : List.of("O", "[OH-]", "CN.O", "O.NC")) {
      var m = molecule(s, true, Molecule.cHelperCIP);
      features(m, s.contains("N") ? Set.of(1) : Set.of(), s.equals("[OH-]") ? Set.of(0) : Set.of());
    }
    for (String s : List.of("CO", "COC", "CC(=O)OC", "O=CC", "CC(=O)N", "C#N", "C[N+](=O)[O-]")) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      features(m, Set.of(), Set.of());
      points(m, Set.of(), Set.of());
    }
  }

  @Test
  void separatedImine() {
    for (int helpers : HELPERS)
      for (boolean explicit : List.of(false, true)) {
        String identity = null;
        for (String s : List.of("C=NCN", "NCN=C", "N(=C)CN", "N(CN)=C", "C(N=C)N", "C(N)N=C")) {
          var m = molecule(s, explicit, helpers);
          Set<Integer> nitrogen = new HashSet<>();
          for (int a = 0; a < m.getAtoms(); a++) {
            if (m.getAtomicNo(a) == 7) {
              nitrogen.add(a);
              assertTrue(AtomFunctionAnalyzer.isBasicNitrogen(m, a));
            } else {
              // Neither carbon has one single and one double bond to N.
              assertTrue(m.getConnAtoms(a) == 1 || m.getAtomPi(a) == 0);
            }
          }
          assertEquals(2, nitrogen.size());
          points(m, nitrogen, Set.of());
          // ionization-003. The double bond on the first carbon is counted on the next one.
          boolean falseAmidine = s.equals("C=NCN") || s.equals("N(=C)CN");
          features(m, falseAmidine ? Set.of(2) : nitrogen, Set.of());
          if (identity == null) identity = m.getIDCode();
          assertEquals(identity, m.getIDCode());
        }
      }
  }

  @Test
  void amidineControls() {
    for (String s : List.of("NC=N", "N=CN", "NC(=N)C", "N=C(N)C", "NC(=[NH2+])C")) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      features(m, Set.of(1), Set.of());
      points(m, Set.of(1), Set.of());
    }
    var m = molecule("C=NCC", false, Molecule.cHelperCIP);
    features(m, Set.of(1), Set.of());
    points(m, Set.of(1), Set.of());
  }

  @Test
  void protonationAndDisconnectedIons() {
    for (String s : List.of("CN", "C[NH3+]", "C[N+](C)(C)C")) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      features(m, Set.of(1), Set.of());
      points(m, Set.of(1), Set.of());
    }
    for (String s : List.of("NCC(=O)O", "[NH3+]CC(=O)[O-]")) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      features(m, Set.of(0), Set.of(s.contains("-") ? 4 : 2));
      points(m, Set.of(0), Set.of(2));
    }
    var salt = molecule("[Ca+2].[Cl-].[Cl-]", false, Molecule.cHelperCIP);
    features(salt, Set.of(0), Set.of(1, 2));
    points(salt, Set.of(0), Set.of(1, 2));
    var phosphoric = molecule("O=P(O)(O)O", false, Molecule.cHelperCIP);
    features(phosphoric, Set.of(), Set.of(1));
    points(phosphoric, Set.of(), Set.of(1));
    var sulfonic = molecule("CS(=O)(=O)O", false, Molecule.cHelperCIP);
    features(sulfonic, Set.of(), Set.of(1));
    points(sulfonic, Set.of(), Set.of(1));
  }

  @Test
  void tetrazoleCenter() {
    for (String s : List.of("c1nnn[nH]1", "c1[nH]nnn1", "c1nn[n-]n1")) {
      var m = molecule(s, false, Molecule.cHelperCIP);
      for (int i = 0; i < 5; i++) m.getAtomCoordinates(i).set(i, i * i, 1 - i);
      var detector = new IonizableGroupDetector(m);
      var points = detector.detect();
      assertEquals(1, points.size());
      var p = points.get(0);
      assertEquals(-1, p.getCharge());
      assertEquals(Set.of(1, 2, 3, 4), Set.copyOf(detector.getIonizableGroups().get(0)));
      assertTrue(Set.of(1, 2, 3, 4).contains(p.getCenterID()));
      for (var q : List.of(p, new ChargePoint(p), ChargePoint.fromString(p.encode(), m))) {
        var c = q.getCenter();
        assertEquals(2.5, c.x);
        assertEquals(7.5, c.y);
        assertEquals(-1.5, c.z);
        assertEquals(1, p.getSimilarity(q));
      }
      features(m, Set.of(), Set.of(p.getCenterID()));
    }
  }
}
