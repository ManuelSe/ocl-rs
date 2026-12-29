import static com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator.getSubFragment;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentDestinationTest {
  private static final boolean PIN = true;

  private static MolDistHistViz parent() {
    var p = new MolDistHistViz(4);
    for (int i = 0; i < 4; i++) {
      var node = new PPNodeViz();
      node.add(390 + i);
      node.addIndexOriginalAtom(i + 7);
      p.addNode(node);
      for (int j = 0; j < i; j++) {
        byte[] h = new byte[80];
        h[3 * (i - j)] = 100;
        p.setDistHist(j, i, h);
      }
    }
    p.realize();
    return p;
  }

  @Test
  void reusedFragment() {
    var p = parent();
    for (int[] old : new int[][] {{0, 1}, {0, 1, 2}}) {
      MolDistHistViz f = getSubFragment(p, new int[] {1, 3});
      var target = getSubFragment(p, old);
      f.copy(target);
      assertEquals(2, target.getNumPPNodes());
      assertEquals(391, target.getNode(0).getInteractionType(0));
      assertArrayEquals(new int[] {10}, target.getNode(1).getArrayIndexOriginalAtoms());
      assertArrayEquals(p.getDistHist(1, 3), target.getDistHist(0, 1));
      assertArrayEquals(PIN ? old : new int[] {1, 3}, target.getArrIndexParentNodes());
      target.getArrIndexParentNodes()[0] = 0;
      assertArrayEquals(new int[] {1, 3}, ((MolDistHistVizFrag) f).getArrIndexParentNodes());
    }
  }

  @Test
  void freshFragment() {
    var p = parent();
    var target = new MolDistHistVizFrag();
    var f = getSubFragment(p, new int[] {1, 2});
    f.copy(target);
    assertArrayEquals(PIN ? null : new int[] {1, 2}, target.getArrIndexParentNodes());
    assertNotSame(f.getArrIndexParentNodes(), target.getArrIndexParentNodes());
  }

  @Test
  void unrelatedMapping() {
    var p = parent();
    var plain = p.copy(new boolean[] {false, true, true, false});
    var noMap = getSubFragment(p, new int[] {1, 2});
    noMap.setArrIndexParentNodes(null);
    for (var source : List.of(plain, noMap)) {
      var target = getSubFragment(p, new int[] {0, 1});
      source.copy(target);
      assertArrayEquals(PIN ? new int[] {0, 1} : null, target.getArrIndexParentNodes());
      assertArrayEquals(new int[] {8}, target.getNode(0).getArrayIndexOriginalAtoms());
    }
  }

  private static final class Guarded extends MolDistHistVizFrag {
    private final Object ready;

    Guarded(MolDistHistVizFrag f) {
      super(f);
      ready = new Object();
    }

    @Override
    public void setArrIndexParentNodes(int[] a) {
      assertNotNull(ready);
      super.setArrIndexParentNodes(a);
    }
  }

  @Test
  void constructorAndPlainTarget() {
    var p = parent();
    var f = getSubFragment(p, new int[] {1, 2});
    for (var target : List.of(new MolDistHistVizFrag(f), new Guarded(f), f.copy())) {
      assertArrayEquals(new int[] {1, 2}, target.getArrIndexParentNodes());
      assertNotSame(f.getArrIndexParentNodes(), target.getArrIndexParentNodes());
      target.getArrIndexParentNodes()[0] = 0;
      assertArrayEquals(new int[] {1, 2}, f.getArrIndexParentNodes());
    }
    var plain = new MolDistHistViz();
    f.copy(plain);
    assertEquals(2, plain.getNumPPNodes());
    assertArrayEquals(new int[] {8}, plain.getNode(0).getArrayIndexOriginalAtoms());
    assertArrayEquals(new int[] {1, 2}, f.getArrIndexParentNodes());
  }
}
