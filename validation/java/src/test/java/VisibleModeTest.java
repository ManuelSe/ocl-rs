import static com.actelion.research.chem.descriptor.flexophore.ConstantsFlexophore.*;
import static com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.flexophore.*;
import org.junit.jupiter.api.Test;

class VisibleModeTest {
  private static final boolean PIN = true;

  // O=C-N. The hard labels are supplied explicitly, not predicted from coordinates.
  private static MolDistHistVizHiddenPPPoints formamide(boolean hard) {
    var m = new Molecule3D();
    m.addAtom(8);
    m.addAtom(6);
    m.addAtom(7);
    m.addBond(0, 1, 2);
    m.addBond(1, 2, 1);
    var g = new MolDistHistViz(2, m);
    if (hard) g.setModeFlexophore(MODE_HARD_PPPOINTS);
    for (int atom : new int[] {0, 2}) {
      var p = new PPNodeViz();
      int label = atom == 0 ? ACCEPTOR_ID : DONOR_ID;
      // sp2 oxygen and nitrogen, encoded as atomic number + (2 << 7).
      p.add(hard ? label : (atom == 0 ? 264 : 263));
      p.addIndexOriginalAtom(atom);
      g.addNode(p);
    }
    var edge = new byte[80];
    edge[5] = 100;
    g.setDistHist(0, 1, edge);
    g.realize();
    return new MolDistHistVizHiddenPPPoints(g);
  }

  @Test
  void hardProjection() {
    var source = formamide(true);
    assertTrue(source.isAcceptor(0));
    assertTrue(source.isDonor(1));
    source.addHiddenPharmacophorePoint((byte) 1);
    var oxygen = source.getMolDistHistVizSkipHidden();
    assertEquals(1, oxygen.getNumPPNodes());
    assertEquals(ACCEPTOR_ID, oxygen.getNode(0).getInteractionType(0));
    assertArrayEquals(new int[] {0}, oxygen.getNode(0).getArrayIndexOriginalAtoms());
    assertEquals(!PIN, oxygen.isAcceptor(0));
    assertEquals(
        PIN ? MODE_SOFT_PPPOINTS : MODE_HARD_PPPOINTS, oxygen.getNode(0).getModeFlexophore());
    assertTrue(source.isAcceptor(0));
    assertEquals(MODE_HARD_PPPOINTS, source.getNode(0).getModeFlexophore());
    source.resetHiddenPharmacophorePoints();
    var both = source.getMolDistHistVizSkipHidden();
    assertEquals(!PIN, both.isAcceptor(0));
    assertTrue(both.isDonor(1));
    assertArrayEquals(source.getDistHist(0, 1), both.getDistHist(0, 1));
  }

  @Test
  void softProjection() {
    var source = formamide(false);
    for (byte hidden = 0; hidden < 2; hidden++) {
      source.resetHiddenPharmacophorePoints();
      source.addHiddenPharmacophorePoint(hidden);
      var expected = source.getNode(1 - hidden);
      var one = source.getMolDistHistVizSkipHidden();
      assertEquals(1, one.getNumPPNodes());
      assertNotSame(expected, one.getNode(0));
      assertEquals(MODE_SOFT_PPPOINTS, one.getNode(0).getModeFlexophore());
      assertArrayEquals(
          expected.getArrayIndexOriginalAtoms(), one.getNode(0).getArrayIndexOriginalAtoms());
      int type = expected.getInteractionType(0);
      assertEquals(type, one.getNode(0).getInteractionType(0));
      if (type == 264) assertTrue(one.isAcceptor(0));
      else {
        assertEquals(263, type);
        assertTrue(one.isDonor(0));
      }
    }
  }
}
