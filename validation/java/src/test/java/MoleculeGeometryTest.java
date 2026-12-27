import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class MoleculeGeometryTest {
  private static final boolean PIN = true;
  private static final double TURN = 2 * Math.PI;

  private static StereoMolecule points(double... xyz) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < xyz.length; i += 3) m.addAtom(xyz[i], xyz[i + 1], xyz[i + 2]);
    return m;
  }

  private static void point(Coordinates c, double x, double y, double z) {
    assertEquals(x, c.x, 2e-14);
    assertEquals(y, c.y, 2e-14);
    assertEquals(z, c.z, 2e-14);
  }

  @Test
  void centroid() {
    var m = points();
    assertNull(m.getCenterOfGravity());
    assertNull(m.getBounds(null));
    m.center();
    m = points(-3, 1, -8, 3, 3, 8, 6, -1, 6);
    m.setAtomicNo(0, 8);
    m.setAtomMass(1, 13);
    assertNull(m.getCenterOfGravity(null));
    assertNull(m.getCenterOfGravity(new int[0]));
    point(m.getCenterOfGravity(), 2, 1, 2);
    point(m.getCenterOfGravity(new int[] {0, 1}), 0, 2, 0);
    var rect = m.getBounds(null);
    assertEquals(-3, rect.x);
    assertEquals(-1, rect.y);
    assertEquals(9, rect.width);
    assertEquals(4, rect.height);
    m.center();
    point(m.getCenterOfGravity(), 0, 0, 0);
    point(m.getCoordinates(0), -5, 0, -10);
    m.translate(2, 1, 2);
    m.translateCoords(4, -4);
    point(m.getCoordinates(2), 10, -5, 6);
    assertSame(rect, m.getBounds(rect));
    assertEquals(1, rect.x);
    assertEquals(-5, rect.y);
    m.scaleCoords(2);
    point(m.getCoordinates(1), 14, -2, 8);
  }

  @Test
  void inferredLength() {
    double saved = getDefaultAverageBondLength();
    try {
      for (double def : new double[] {.5, 24, 100}) {
        setDefaultAverageBondLength(def);
        for (var m : new StereoMolecule[] {points(), points(0, 0, 0), points(0, 0, 0, 0, 0, 0)}) {
          assertEquals(def, m.getAverageBondLength());
          assertEquals(7, m.getAverageBondLength(7.));
          assertEquals(def, m.getAverageBondLength(m.getAllAtoms(), 0));
          assertEquals(7, m.getAverageBondLength(m.getAllAtoms(), 0, 7));
        }
        var m = points(0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 15);
        assertEquals(3, m.getAverageBondLength());
        assertEquals(3, m.getAverageBondLength(false));
        assertEquals(3, m.getAverageBondLength(true));
        assertEquals(3, m.getAverageBondLength(7.));
        assertEquals(3, m.getAverageBondLength(4, 0));
        assertEquals(3, m.getAverageBondLength(4, 0, 7.));
        assertEquals(7, m.getAverageBondLength(2, 0, 7.));
        var coords = new Coordinates[] {new Coordinates(), new Coordinates(3, 4, 0)};
        assertEquals(3, m.getAverageBondLength(2, 0, 7, coords));
      }
    } finally {
      setDefaultAverageBondLength(saved);
    }
  }

  @Test
  void edgeSelection() {
    var m = points(0, 0, 0, 0, 0, 5, 0, 12, 5, 3, 12, 5);
    m.setAtomicNo(0, 26);
    m.addBond(0, 1, cBondTypeMetalLigand);
    assertEquals(5, m.getAverageBondLength());
    m.addBond(1, 2, cBondTypeSingle);
    assertEquals(12, m.getAverageBondLength());
    m.addBond(2, 3, cBondTypeSingle);
    assertEquals(7.5, m.getAverageBondLength());
    m.setBondQueryFeature(2, 1 << cBondQFBridgeMinShift, true);
    assertTrue(m.isBondBridge(2));
    assertEquals(1, m.getBondBridgeMinSize(2));
    assertEquals(1, m.getBondBridgeMaxSize(2));
    assertEquals(12, m.getAverageBondLength());
    m.setBondQueryFeature(1, 1 << cBondQFBridgeMinShift, true);
    assertEquals(5, m.getAverageBondLength());
    for (int mass : new int[] {0, 2}) {
      var h = points(0, 0, 0, 3, 0, 0, 3, 4, 0);
      h.setAtomicNo(2, 1);
      h.setAtomMass(2, mass);
      h.addBond(0, 1, cBondTypeSingle);
      h.addBond(1, 2, cBondTypeSingle);
      assertEquals(3.5, h.getAverageBondLength(false));
      assertEquals(mass == 0 ? 3 : 3.5, h.getAverageBondLength(true));
    }
  }

  @Test
  void orientation() {
    for (int x = -5; x <= 5; x++)
      for (int y = -5; y <= 5; y++)
        if (x != 0 || y != 0) {
          double angle = Math.atan2(x, y);
          assertEquals(angle, getAngle(2, 3, 2 + x, 3 + y), 1e-15);
          var m = points(2, 3, 0, 2 + x, 3 + y, 4);
          m.addBond(0, 1, cBondTypeSingle);
          assertEquals(angle, m.getBondAngle(0, 1), 1e-15);
        }
    for (int i = -48; i <= 48; i++)
      for (int j = -48; j <= 48; j++) {
        double a = i * Math.PI / 48, b = j * Math.PI / 48, diff = getAngleDif(a, b);
        assertEquals(Math.sin(a - b), Math.sin(diff), 6e-16);
        assertEquals(Math.cos(a - b), Math.cos(diff), 6e-16);
        assertTrue(Math.abs(diff) <= Math.PI);
      }
    for (int s : new int[] {-1, 1}) assertEquals(s * Math.PI, getAngleDif(s * Math.PI, 0));
  }

  @Test
  void largeDifference() {
    double x = 0x1.0p60;
    assertEquals(x, x - TURN);
    double turns = 128 * TURN, legacy = turns;
    for (int i = 0; i < 128; i++) legacy -= TURN;
    assertNotEquals(0, legacy);
    assertEquals(PIN ? legacy : 0, getAngleDif(turns, 0));
    if (!PIN) {
      for (double a : new double[] {x, Double.MAX_VALUE, -Double.MAX_VALUE}) {
        assertEquals(
            a % TURN > Math.PI ? a % TURN - TURN : a % TURN < -Math.PI ? a % TURN + TURN : a % TURN,
            getAngleDif(a, 0));
        assertTrue(Math.abs(getAngleDif(a, -a)) <= Math.PI);
      }
      assertTrue(Double.isNaN(getAngleDif(Double.POSITIVE_INFINITY, 1)));
    }
  }

  @Test
  void torsion() {
    int[] forward = {0, 1, 2, 3}, reverse = {3, 2, 1, 0};
    for (int i = -23; i <= 23; i++) {
      double a = i * Math.PI / 24;
      var m = points(0, 1, 0, 0, 0, 0, 2, 0, 0, 2, Math.cos(a), Math.sin(a));
      assertEquals(-a, m.calculateTorsion(forward), 1e-15);
      m.translate(-3, 4, 5);
      assertEquals(-a, m.calculateTorsion(reverse), 2e-15);
      m.rotateCoords(1, 2, .5);
      assertEquals(-a, m.calculateTorsion(forward), 3e-15);
    }
  }

  @Test
  void planarTransforms() {
    var m = points(4, 2, 1, 1, 3, -3);
    m.rotateCoords(1, 2, Math.PI / 2);
    point(m.getCoordinates(0), 1, 5, 1);
    point(m.getCoordinates(1), 0, 2, -3);
    m.setAtomSelection(1, true);
    m.zoomAndRotateInit(1, 2);
    m.zoomAndRotate(2, -Math.PI / 2, true);
    point(m.getCoordinates(0), 1, 5, 1);
    point(m.getCoordinates(1), 1, 4, -3);
    m.zoomAndRotate(1, 0, false);
    point(m.getCoordinates(1), 0, 2, -3);
    m.flipCoordinates(1, 2, 0);
    point(m.getCoordinates(1), 2, 2, -3);
  }

  @Test
  void wedgeReflection() {
    for (String smiles : new String[] {"F[C@](Cl)(Br)I", "F[C@@H](Cl)Br"}) {
      var m = new SmilesParser().parseMolecule(smiles);
      String id = m.getIDCode();
      int[] bonds = new int[m.getAllBonds()];
      for (int i = 0; i < bonds.length; i++) bonds[i] = m.getBondType(i);
      int changed = 0;
      m.flipCoordinates(1, 2, .3);
      for (int i = 0; i < bonds.length; i++) {
        int before = bonds[i], after = m.getBondType(i);
        if (before != after) changed++;
        assertEquals(
            before == cBondTypeUp ? cBondTypeDown : before == cBondTypeDown ? cBondTypeUp : before,
            after);
      }
      assertTrue(changed > 0);
      assertEquals(id, new StereoMolecule(m).getIDCode());
      m.flipCoordinates(1, 2, .3);
      for (int i = 0; i < bonds.length; i++) assertEquals(bonds[i], m.getBondType(i));
    }
  }
}
