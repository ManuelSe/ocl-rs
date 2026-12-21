import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.ConformerSet;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;

class ConformerSetAuditTest {
  private static final boolean PIN = true;

  private static byte[] bytes(String s) {
    return s.getBytes(StandardCharsets.UTF_8);
  }

  private static void check(int n, boolean mirror, boolean affected) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42L);
    var m = parser.parseMolecule("CCO");
    m.setAtomZ(0, 1);
    var c = new Canonizer(m);
    String id = c.getIDCode();
    var poses = new String[n];
    for (int i = 0; i < n; i++) {
      m.setAtomZ(0, (i % 2 == 0 ? 1 : -1) * (1 + 0.05 * i));
      c.invalidateCoordinates();
      poses[i] = c.getEncodedCoordinates(true);
    }
    String data = String.join(" ", poses) + (mirror ? ConformerSet.PLUS_ENANTIOMERS : "");
    var text = new ConformerSet(id + " " + data);
    assertEquals(mirror ? 2 * n : n, text.size());
    if (PIN && affected) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> new ConformerSet(bytes(id), bytes(data)));
      return;
    }
    var raw = new ConformerSet(bytes(id), bytes(data));
    assertEquals(text.size(), raw.size());
    for (int i = 0; i < raw.size(); i++) {
      var r = raw.get(i);
      assertEquals(i >= n, r.isEnantiomer());
      for (int a = 0; a < m.getAllAtoms(); a++) {
        assertEquals(0, r.getCoordinates(a).distance(text.get(i).getCoordinates(a)), 1e-12);
        if (i >= n) {
          assertEquals(raw.get(i - n).getX(a), r.getX(a));
          assertEquals(raw.get(i - n).getY(a), r.getY(a));
          assertEquals(-raw.get(i - n).getZ(a), r.getZ(a));
        }
      }
    }
  }

  @Test void byteArrayEnd() {
    for (int n = 2; n <= 12; n++) check(n, false, true);
    check(1, true, true);
  }

  @Test void suffixControl() {
    check(1, false, false);
    for (int n = 2; n <= 12; n++) check(n, true, false);
    assertTrue(new ConformerSet((byte[]) null, null).isEmpty());
  }
}
