import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class OxidationStateAuditTest {
  private record Example(String smiles, int net, int hydrogen, int... states) {}

  @Test
  void molecularBalances() {
    var panel =
        List.of(
            new Example("C", 0, 4, -4),
            new Example("CC", 0, 6, -3, -3),
            new Example("C=C", 0, 4, -2, -2),
            new Example("C#C", 0, 2, -1, -1),
            new Example("CO", 0, 4, -2, -2),
            new Example("C=O", 0, 2, 0, -2),
            new Example("OC=O", 0, 2, -2, 2, -2),
            new Example("O=C=O", 0, 0, -2, 4, -2),
            new Example("[C-]#[O+]", 0, 0, 2, -2),
            new Example("CCO", 0, 6, -3, -1, -2),
            new Example("CC=O", 0, 4, -3, 1, -2),
            new Example("CC(=O)O", 0, 4, -3, 3, -2, -2),
            new Example("[O-]C(=O)C", -1, 3, -2, 3, -2, -3),
            new Example("C#N", 0, 1, 2, -3),
            new Example("N#N", 0, 0, 0, 0),
            new Example("N=N", 0, 2, -1, -1),
            new Example("NN", 0, 4, -2, -2),
            new Example("N", 0, 3, -3),
            new Example("[NH4+]", 1, 4, -3),
            new Example("[O-][N+](=O)[O-]", -1, 0, -2, 5, -2, -2),
            new Example("C[N+](=O)[O-]", 0, 3, -2, 3, -2, -2),
            new Example("O=O", 0, 0, 0, 0),
            new Example("OO", 0, 2, -1, -1),
            new Example("O", 0, 2, -2),
            new Example("[OH-]", -1, 1, -2),
            new Example("FOF", 0, 0, -1, 2, -1),
            new Example("CCl", 0, 3, -2, -1),
            new Example("ClC(Cl)(Cl)Cl", 0, 0, -1, 4, -1, -1, -1),
            new Example("FCl", 0, 0, -1, 1),
            new Example("CS", 0, 4, -2, -2),
            new Example("S=C=S", 0, 0, -2, 4, -2),
            new Example("O=S=O", 0, 0, -2, 4, -2),
            new Example("OS(=O)(=O)O", 0, 2, -2, 6, -2, -2, -2),
            new Example("OP(=O)(O)O", 0, 3, -2, 5, -2, -2, -2),
            new Example("[BH4-]", -1, 4, 3),
            new Example("[AlH4-]", -1, 4, 3),
            new Example("[SiH4]", 0, 4, 4),
            new Example("C[Li]", 0, 3, -4, 1),
            new Example("[Na+].[Cl-]", 0, 0, 1, -1),
            new Example("[Fe+3]", 3, 0, 3),
            new Example("c1ccccc1", 0, 6, -1, -1, -1, -1, -1, -1),
            new Example("n1cncnc1", 0, 3, -3, 2, -3, 2, -3, 2));
    for (var e : panel)
      for (boolean expand : new boolean[] {false, true}) {
        var m = new SmilesParser().parseMolecule(e.smiles);
        if (expand) ConformerGenerator.addHydrogenAtoms(m);
        m.ensureHelperArrays(cHelperRings);
        assertEquals(e.states.length, m.getAtoms(), e.smiles);
        int hState =
            switch (e.smiles) {
              case "[BH4-]", "[AlH4-]", "[SiH4]" -> -1;
              default -> 1;
            };
        int net = 0, sum = 0, h = 0;
        for (int i = 0; i < m.getAllAtoms(); i++) {
          net += m.getAtomCharge(i);
          int ox = m.getOxidationState(i);
          if (i >= m.getAtoms()) {
            assertEquals(1, m.getAtomicNo(i));
            assertEquals(hState, ox, e.smiles);
            h++;
          } else assertEquals(e.states[i], ox, e.smiles);
          int implicit = m.getImplicitHydrogens(i);
          if (expand) assertEquals(0, implicit, e.smiles);
          sum += ox + implicit * hState;
          h += implicit;
        }
        assertEquals(e.hydrogen, h, e.smiles);
        assertEquals(e.net, net, e.smiles);
        assertEquals(net, sum, e.smiles);
      }
  }

  @Test
  void classifications() {
    var negative = Set.of(7, 8, 9, 15, 16, 17, 33, 34, 35, 52, 53);
    var gases = Set.of(2, 10, 18, 36, 54, 86);
    for (int z = 1; z <= 118; z++) {
      boolean positive =
          z <= 103 && z != 1 && z != 6 && !negative.contains(z) && !gases.contains(z);
      assertEquals(positive, isAtomicNoElectropositive(z));
      assertEquals(negative.contains(z), isAtomicNoElectronegative(z));
      assertEquals(gases.contains(z), isAtomicNoNobleGas(z));
      var m = new StereoMolecule();
      m.addAtom(z);
      assertEquals(positive, m.isElectropositive(0));
      assertEquals(negative.contains(z), m.isElectronegative(0));
    }
    var m = new StereoMolecule();
    m.addBond(m.addAtom(6), m.addAtom(7), cBondTypeSingle);
    m.setAtomList(1, new int[] {8, 7});
    m.ensureHelperArrays(cHelperRings);
    assertTrue(m.isElectronegative(1));
    assertEquals(1, m.getAtomElectronegativeNeighbours(0));
    m.setBondQueryFeature(0, 1 << cBondQFBridgeMinShift, true);
    m.ensureHelperArrays(cHelperRings);
    assertTrue(m.isBondBridge(0));
    assertEquals(0, m.getAtomElectronegativeNeighbours(0));
    assertEquals(1, m.getAtomZValue(0));
    m.setAtomList(1, new int[] {6, 7});
    assertFalse(m.isElectronegative(1));
    m.setAtomList(1, new int[] {7, 8}, true);
    assertFalse(m.isElectronegative(1));
    var metal = new StereoMolecule();
    metal.addAtom(11);
    metal.setAtomList(0, new int[] {3, 11, 19});
    assertTrue(metal.isElectropositive(0));
    metal.setAtomList(0, new int[] {3, 6});
    assertFalse(metal.isElectropositive(0));
    metal.setAtomList(0, new int[] {3, 11}, true);
    assertFalse(metal.isElectropositive(0));
  }

  @Test
  void neighborsAndBondOrders() {
    // Compare the heteroatom count and Hendrickson Z-value for atom zero.
    for (var entry :
        Map.of(
                "CCl", new int[] {1, 1},
                "C=O", new int[] {1, 2},
                "C#N", new int[] {1, 3},
                "C(=O)(O)C", new int[] {2, 3},
                "C(F)(F)(F)F", new int[] {4, 4},
                "C[Li]", new int[] {0, 0},
                "c1ncccc1", new int[] {1, 1},
                "c1ncncn1", new int[] {2, 3})
            .entrySet()) {
      var m = new SmilesParser().parseMolecule(entry.getKey());
      m.ensureHelperArrays(cHelperRings);
      assertEquals(entry.getValue()[0], m.getAtomElectronegativeNeighbours(0), entry.getKey());
      assertEquals(entry.getValue()[1], m.getAtomZValue(0), entry.getKey());
    }
  }

  @Test
  void limitsAndConventions() {
    // Phosphorus ignores directly bonded H. Noble gases return zero before bonding is inspected.
    for (String s : List.of("P", "[PH3]", "[Xe](F)F")) {
      var m = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule(s);
      m.ensureHelperArrays(cHelperRings);
      assertEquals(0, m.getOxidationState(0));
    }
    assertEquals(103, cElectronegativity.length);
    // Distinguish real elements from the R1, R and Ala labels. These are
    // index-boundary probes and do not assign scientific values to such bonds.
    for (int z : new int[] {102, 103, 104, 112, 118, 142, 154, 171}) {
      var m = new StereoMolecule();
      m.addBond(m.addAtom(6), m.addAtom(z), cBondTypeSingle);
      m.ensureHelperArrays(cHelperRings);
      if (z <= 103) {
        assertEquals(-4, m.getOxidationState(0));
        assertEquals(1, m.getOxidationState(1));
      } else {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> m.getOxidationState(0));
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> m.getOxidationState(1));
      }
    }
  }
}
