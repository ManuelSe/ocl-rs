import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.clipboard.external.ChemDrawCDX;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.*;
import org.junit.jupiter.api.Test;

class CdxEnhancedStereoTest {
  private static final boolean PIN = true;

  private record Stereo(int type, int group) {}

  // Read bounded short properties on each node. Ignore object IDs and property order.
  private static void read(ByteBuffer data, int object, List<Stereo> nodes) {
    int type = -1, group = -1;
    for (;;) {
      int key = Short.toUnsignedInt(data.getShort());
      if (key == 0) break;
      if (key >= 0x8000) {
        data.getInt();
        read(data, key, nodes);
        continue;
      }
      int size = Short.toUnsignedInt(data.getShort());
      if (key == 0x0446) {
        assertEquals(0x8004, object);
        assertEquals(1, size);
        assertEquals(-1, type);
        type = Byte.toUnsignedInt(data.get());
      } else if (key == 0x0447) {
        assertEquals(0x8004, object);
        assertEquals(2, size);
        assertEquals(-1, group);
        group = Short.toUnsignedInt(data.getShort());
      } else {
        data.position(data.position() + size);
      }
    }
    if (object == 0x8004) nodes.add(new Stereo(type, group));
  }

  private static List<Stereo> export(int mode, boolean shared, String left, String right)
      throws Exception {
    var m = new SmilesParser().parseMolecule("F[C" + left + "H](Cl)C[C" + right + "H](Br)I");
    m.setAtomESR(1, mode, 0);
    m.setAtomESR(4, mode, shared ? 0 : 1);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.validate();
    for (int atom : new int[] {1, 4}) {
      assertTrue(m.isAtomStereoCenter(atom));
      assertEquals(mode, m.getAtomESRType(atom));
    }
    var data = ByteBuffer.wrap(new ChemDrawCDX().getChemDrawBuffer(m)).order(ByteOrder.LITTLE_ENDIAN);
    assertEquals(0x3030313044436a56L, data.getLong());
    data.position(28);
    var nodes = new ArrayList<Stereo>();
    read(data, 0x8000, nodes);
    assertFalse(data.hasRemaining());
    assertEquals(7, nodes.size());
    for (int i : new int[] {0, 2, 3, 5, 6}) assertEquals(new Stereo(-1, -1), nodes.get(i));
    int first = mode == Molecule.cESRTypeAbs ? -1 : 1;
    assertEquals(first, nodes.get(1).group());
    assertEquals(first == -1 || shared ? first : 2, nodes.get(4).group());
    return List.of(nodes.get(1), nodes.get(4));
  }

  @Test
  void orGroups() throws Exception {
    for (boolean shared : new boolean[] {true, false})
      for (String left : List.of("@", "@@"))
        for (String right : List.of("@", "@@"))
          for (Stereo node : export(Molecule.cESRTypeOr, shared, left, right))
            assertEquals(PIN ? 5 : 3, node.type());
  }

  @Test
  void absoluteAnd() throws Exception {
    for (String left : List.of("@", "@@"))
      for (String right : List.of("@", "@@")) {
        for (Stereo node : export(Molecule.cESRTypeAbs, false, left, right))
          assertEquals(2, node.type());
        for (boolean shared : new boolean[] {true, false})
          for (Stereo node : export(Molecule.cESRTypeAnd, shared, left, right))
            assertEquals(4, node.type());
      }
  }
}
