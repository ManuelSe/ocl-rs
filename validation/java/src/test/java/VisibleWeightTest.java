import static com.actelion.research.chem.descriptor.flexophore.MolDistHistVizHelper.setWeightsFromCategory;
import static com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator.getSubFragment;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class VisibleWeightTest {
  private static final boolean PIN = true;

  private static List<MolDistHistViz> graphs() {
    var m = new Molecule3D();
    m.addAtom(8);
    m.addAtom(6);
    m.addAtom(7);
    m.addBond(0, 1, 2);
    m.addBond(1, 2, 1);
    var g = new MolDistHistViz(3, m);
    for (int atom = 0; atom < 3; atom++) {
      var p = new PPNodeViz();
      p.add(256 + m.getAtomicNo(atom));
      p.addIndexOriginalAtom(atom);
      g.addNode(p);
      for (int j = 0; j < atom; j++) {
        byte[] h = new byte[80];
        h[j + atom + 2] = 100;
        g.setDistHist(j, atom, h);
      }
    }
    g.realize();
    return List.of(g, new MolDistHistVizHiddenPPPoints(g), getSubFragment(g, new int[] {0, 1, 2}));
  }

  private static int slot(MolDistHistViz g, int atom) {
    for (int i = 0; i < 3; i++) if (g.getNode(i).getArrayIndexOriginalAtoms()[0] == atom) return i;
    throw new AssertionError("missing atom " + atom);
  }

  private static void apply(MolDistHistViz g, boolean reversed) {
    int o = slot(g, 0), c = slot(g, 1), n = slot(g, 2);
    int originalO = g.getNode(o).getIndex();
    int originalN = g.getNode(n).getIndex();
    g.setNodeWeight(c, 2.5);
    g.addMandatoryPharmacophorePoint(c);
    int[] labels = {2, 1, 0};
    setWeightsFromCategory(g, labels);
    setWeightsFromCategory(g, labels);
    assertArrayEquals(new int[] {2, 1, 0}, labels);
    assertEquals(originalO, g.getNode(o).getIndex());
    assertEquals(originalN, g.getNode(n).getIndex());
    assertEquals(2.5, g.getWeightPharmacophorePoint(c));
    assertTrue(g.isMandatoryPharmacophorePoint(c));
    assertEquals(2, g.getNumMandatoryPharmacophorePoints());
    assertTrue(g.isMandatoryPharmacophorePoint(reversed ? n : o));
    assertFalse(g.isMandatoryPharmacophorePoint(reversed ? o : n));
    assertEquals(2, g.getWeightPharmacophorePoint(reversed ? n : o));
    assertEquals(.5, g.getWeightPharmacophorePoint(reversed ? o : n));
  }

  @Test
  void swapped() {
    for (var g : graphs()) {
      g.swapNodes(slot(g, 0), slot(g, 2));
      apply(g, PIN);
    }
  }

  @Test
  void ordered() {
    for (var g : graphs()) {
      g.swapNodes(slot(g, 0), slot(g, 2));
      g.canonize();
      g.canonize();
      apply(g, false);
    }
  }
}
