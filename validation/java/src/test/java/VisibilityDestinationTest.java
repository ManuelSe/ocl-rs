import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import org.junit.jupiter.api.Test;

class VisibilityDestinationTest {
  private static final boolean PIN = true;

  private static MolDistHistViz plain(int n) {
    var v = new MolDistHistViz(n);
    for (int i = 0; i < n; i++) {
      var node = new PPNodeViz();
      node.add(390 + i);
      v.addNode(node);
      for (int j = 0; j < i; j++) {
        var h = new byte[80];
        h[6 * j + i] = 100;
        v.setDistHist(i, j, h);
      }
    }
    v.realize();
    return v;
  }

  @Test
  void grow() {
    var dest = new MolDistHistVizHiddenPPPoints(plain(2));
    var source = plain(5);
    source.copy(dest);
    assertEquals(5, dest.getSizeSkipHidden());
    if (PIN)
      assertThrowsExactly(ArrayIndexOutOfBoundsException.class, () -> dest.getNodeSkipHidden(4));
    else {
      assertSame(dest.getNode(4), dest.getNodeSkipHidden(4));
      assertArrayEquals(source.getDistHist(1, 4), dest.getDistHistSkipHidden(1, 4));
    }
  }

  @Test
  void replace() {
    var dest = new MolDistHistVizHiddenPPPoints(plain(5));
    for (byte i = 0; i < 4; i++) dest.addHiddenPharmacophorePoint(i);
    plain(2).copy(dest);
    assertEquals(PIN ? -2 : 2, dest.getSizeSkipHidden());
    if (!PIN) assertSame(dest.getNode(1), dest.getNodeSkipHidden(1));
  }

  @Test
  void transfer() {
    var source = new MolDistHistVizHiddenPPPoints(plain(4));
    var dest = new MolDistHistVizHiddenPPPoints(plain(4));
    source.addHiddenPharmacophorePoint((byte) 0);
    dest.addHiddenPharmacophorePoint((byte) 3);
    source.copy(dest);
    assertEquals(3, dest.getSizeSkipHidden());
    assertSame(dest.getNode(PIN ? 0 : 1), dest.getNodeSkipHidden(0));
    dest.resetHiddenPharmacophorePoints();
    assertEquals(4, dest.getSizeSkipHidden());
    assertEquals(3, source.getSizeSkipHidden());
    assertSame(source.getNode(1), source.getNodeSkipHidden(0));
  }

  @Test
  void constructors() {
    var source = new MolDistHistVizHiddenPPPoints(plain(4));
    source.addHiddenPharmacophorePoint((byte) 0);
    var copy = new MolDistHistVizHiddenPPPoints(source);
    var plainView = new MolDistHistVizHiddenPPPoints((MolDistHistViz) source);
    assertEquals(4, plainView.getSizeSkipHidden());
    assertEquals(3, copy.getSizeSkipHidden());
    assertSame(copy.getNode(1), copy.getNodeSkipHidden(0));
    assertNotSame(source.getNodeSkipHidden(0), copy.getNodeSkipHidden(0));
    source.resetHiddenPharmacophorePoints();
    assertEquals(3, copy.getSizeSkipHidden());
  }
}
