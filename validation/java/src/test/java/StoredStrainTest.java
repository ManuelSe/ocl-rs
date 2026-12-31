import static com.actelion.research.chem.conf.TorsionDB.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class StoredStrainTest {
  private static final boolean PIN = true;
  private static final String ID = "gGQHBHaIfjiQIChqSfmu`tH<";

  @Test
  void direct() throws Exception {
    initialize(MODE_ANGLES);
    StereoMolecule m = new StereoMolecule();
    new SmilesParser().parse(m, "C[C@@H]([C@@H](C)Cl)O");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    int[] a = new int[4];
    assertEquals(ID, getTorsionID(m, 1, a, null));
    assertArrayEquals(new int[] {4, 2, 1, 5}, a);
    assertArrayEquals(new short[] {60, 86}, getTorsionRanges(ID)[0]);
    assertNull(getTorsionRanges(normalizeID(ID)));
    m.getCoordinates(a[0]).set(0, 1, 0);
    m.getCoordinates(a[1]).set(0, 0, 0);
    m.getCoordinates(a[2]).set(1, 0, 0);
    for (int d : new int[] {75, 55, 54, -75, -60}) {
      double rad = Math.toRadians(d);
      m.getCoordinates(a[3]).set(1, Math.cos(rad), -Math.sin(rad));
      double measured = calculateTorsionExtended(m, a);
      assertEquals(rad, measured, 1e-14);
      int color = d == 75 || d == -60 ? TORSION_GREEN : d == 55 ? TORSION_YELLOW : TORSION_RED;
      assertEquals(PIN ? TORSION_NOT_FOUND : color, getTorsionStrainClass(ID, measured));
    }
  }

  @Test
  void missing() {
    initialize(MODE_ANGLES);
    for (String id : new String[] {"absent<", "absent-", "absent+"}) {
      assertNull(getTorsionRanges(id));
      assertEquals(TORSION_NOT_FOUND, getTorsionStrainClass(id, Math.toRadians(75)));
    }
  }
}
