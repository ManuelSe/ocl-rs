import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.phesa.pharmacophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ChargedDonorTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String smiles, boolean explicit) {
    var m = new SmilesParser().parseMolecule(smiles);
    if (explicit) ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void examine(
      String smiles, int charge, Set<Integer> atoms, int donorCount, double weight) {
    for (boolean explicit : new boolean[] {false, true}) {
      var m = molecule(smiles, explicit);
      var detector = new ChargedGroupDetector(m);
      assertTrue(detector.getChargedGroups().isEmpty());
      var points = detector.detect();
      assertEquals(charge == 0 ? 0 : 1, points.size(), smiles);
      assertEquals(points.size(), detector.getChargedGroups().size());
      if (charge != 0) {
        var group = detector.getChargedGroups().get(0);
        assertEquals(atoms.size(), group.size(), smiles);
        assertEquals(atoms, new HashSet<>(group), smiles);
        assertEquals(charge, points.get(0).getCharge());
        if (group.size() > 1) assertEquals(6, m.getAtomicNo(points.get(0).getCenterID()));
      }
      if (!explicit) continue;
      Map<Integer, Double> h = new HashMap<>(), acceptors = new HashMap<>();
      ChemPLP.identifyHBondFunctionality(
          m, new HashSet<>(), new HashSet<>(), new HashSet<>(), new HashSet<>(), acceptors, h);
      assertEquals(donorCount, h.size(), smiles);
      for (int a = m.getAtoms(); a < m.getAllAtoms(); a++) {
        int d = m.getConnAtom(a, 0);
        assertEquals(m.getAtomicNo(d) == 7, PharmacophoreCalculator.isDonorHydrogen(m, a));
        assertEquals(m.getAtomicNo(d) == 7, PharmacophoreCalculator.isDonorHeavyAtom(m, d));
        if (atoms.contains(d) && m.getAtomicNo(d) == 7) assertEquals(weight, h.get(a), 1e-15);
        else assertFalse(h.containsKey(a));
      }
      if (charge < 0) {
        assertEquals(Map.of(2, .5, 3, .5), acceptors);
        for (int a = 0; a < 4; a++) assertEquals(a >= 2, PharmacophoreCalculator.isAcceptor(m, a));
      }
    }
  }

  @Test
  void localCharge() {
    examine("C[NH2+]C", 1, Set.of(1), 2, 1);
    examine("C=[NH+]C", 1, Set.of(1), 1, 1);
    examine("C=[NH+]CN", 1, Set.of(1), 1, 1);
    examine("N=C(N)N", 0, Set.of(), 0, 0);
    examine("C[N+](=O)[O-]", 0, Set.of(), 0, 0);
    examine("CC(=O)[O-]", -1, Set.of(1, 2, 3), 0, 0);
  }

  @Test
  void resonance() {
    for (int n : new int[] {0, 2, 3}) {
      String s =
          switch (n) {
            case 0 -> "[NH2+]=C(N)N";
            case 2 -> "NC(=[NH2+])N";
            default -> "NC(N)=[NH2+]";
          };
      examine(s, 1, PIN ? Set.of(n) : Set.of(0, 1, 2, 3), PIN ? 2 : 6, PIN ? 1 : 1. / 3);
    }
    examine("CC(=[NH2+])N", 1, PIN ? Set.of(2) : Set.of(1, 2, 3), PIN ? 2 : 4, PIN ? 1 : .5);
    examine("CC(N)=[NH2+]", 1, PIN ? Set.of(3) : Set.of(1, 2, 3), PIN ? 2 : 4, PIN ? 1 : .5);
    examine("C[NH+]=CN", 1, PIN ? Set.of(1) : Set.of(1, 2, 3), PIN ? 1 : 3, PIN ? 1 : .5);
    examine("NC=[NH+]C", 1, PIN ? Set.of(2) : Set.of(0, 1, 2), PIN ? 1 : 3, PIN ? 1 : .5);
  }
}
