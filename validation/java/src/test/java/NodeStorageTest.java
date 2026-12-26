import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import org.junit.jupiter.api.Test;

class NodeStorageTest {
  private static final boolean PIN = true;

  @Test void appendAfterRealize() {
    for (int size = 0; size <= 9; size++) {
      PPNode node = new PPNode();
      PPNode direct = new PPNode();
      for (int i = 0; i < size; i++) {
        node.add(i + 6);
        direct.add(i + 6);
      }
      node.realize();
      direct.add(16);
      direct.realize();
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> node.add(16));
      } else {
        node.add(16);
        node.realize();
        assertEquals(size + 1, node.getInteractionTypeCount());
        assertArrayEquals(direct.get(), node.get());
      }
    }
    MolDistHistViz h = new MolDistHistViz(3);
    for (int id : new int[]{7, 8, 6}) {
      PPNodeViz node = new PPNodeViz();
      node.add(id);
      h.addNode(node);
    }
    byte[] near = new byte[80], far = new byte[80];
    near[4] = far[8] = 100;
    h.setDistHist(0, 1, near);
    h.setDistHist(0, 2, near);
    h.setDistHist(1, 2, far);
    h.realize();
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class,
          () -> MolDistHistViz.summarizeAlkaneCluster(h, 4));
    } else {
      MolDistHistViz result = MolDistHistViz.summarizeAlkaneCluster(h, 4);
      assertEquals(2, result.getNumPPNodes());
      int seen = 0;
      for (int i = 0; i < 2; i++) {
        PPNode node = result.getNode(i);
        int bits = 0;
        for (int j = 0; j < node.getInteractionTypeCount(); j++)
          bits |= 1 << node.getInteractionType(j);
        if (bits == ((1 << 6) | (1 << 7))) seen |= 1;
        if (bits == (1 << 8)) seen |= 2;
      }
      assertEquals(3, seen);
    }
  }

  @Test void duplicateDoesNotGrow() {
    PPNode plain = new PPNode();
    plain.add(6);
    plain.add(6);
    plain.realize();
    PPNode finalized = new PPNode();
    finalized.add(6);
    finalized.realize();
    byte[] storage = finalized.get();
    finalized.add(6);
    assertSame(storage, finalized.get());
    finalized.realize();
    assertEquals(1, finalized.getInteractionTypeCount());
    assertArrayEquals(plain.get(), finalized.get());
  }
}
