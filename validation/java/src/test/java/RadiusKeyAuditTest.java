import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.conf.VDWRadii;
import com.actelion.research.util.IntArrayComparator;
import java.util.*;
import org.junit.jupiter.api.Test;

class RadiusKeyAuditTest {
  @Test void orderAndPrefixes() {
    var keys = new ArrayList<int[]>();
    int[] alphabet = {Integer.MIN_VALUE, -1, 0, 1, Integer.MAX_VALUE};
    keys.add(new int[0]);
    for (int a : alphabet) {
      keys.add(new int[]{a});
      for (int b : alphabet) {
        keys.add(new int[]{a, b});
        for (int c : alphabet) keys.add(new int[]{a, b, c});
      }
    }
    keys.add(null);
    var comparator = new IntArrayComparator();
    // Preorder on a prefix tree in ascending signed order, null last.
    for (int i = 0; i < keys.size(); i++) {
      int[] a = keys.get(i);
      for (int j = 0; j < keys.size(); j++) {
        int[] b = keys.get(j);
        assertEquals(Integer.compare(i, j), comparator.compare(a, b == null ? null : b.clone()));
      }
    }
    var tree = new TreeSet<>(comparator);
    for (int i = keys.size() - 1; i >= 0; i--) tree.add(keys.get(i));
    assertEquals(keys, new ArrayList<>(tree));
  }

  @Test void radiusPairs() {
    // Atomic number, Alvarez and largest listed Pyykkö radius in pm.
    // See docs/radius-keys.md for independent sources and table selection.
    for (int[] row : new int[][] {
        {1,120,32}, {6,177,75}, {7,166,71}, {8,150,63}, {9,146,64},
        {10,158,96}, {11,250,160}, {18,183,107}, {29,238,120},
        {36,225,121}, {54,206,135}
    }) {
      assertEquals(row[1] / 100f, VDWRadii.getVDWRadius(row[0]));
      assertEquals(row[2] / 100f, VDWRadii.getCovalentRadius(row[0]));
    }
  }

  @Test void radiusBoundaries() {
    assertEquals(2.70f, VDWRadii.getVDWRadius(99));
    assertEquals(1.57f, VDWRadii.getCovalentRadius(118));
    for (int z = 100; z <= 255; z++) {
      assertEquals(1.77f, VDWRadii.getVDWRadius(z));
      if (z > 118) assertEquals(0.75f, VDWRadii.getCovalentRadius(z));
    }
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> VDWRadii.getVDWRadius(-1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> VDWRadii.getCovalentRadius(-1));
  }
}
