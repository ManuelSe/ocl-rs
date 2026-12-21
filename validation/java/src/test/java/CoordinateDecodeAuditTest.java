import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;

class CoordinateDecodeAuditTest {
  private static final boolean PIN = true;

  private static byte[] bytes(String s) {
    return s.getBytes(StandardCharsets.US_ASCII);
  }

  private static StereoMolecule pair(String smiles, boolean spatial) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.getAtomCoordinates(0).set(2, -1, 0);
    m.getAtomCoordinates(1).set(3.5, -1, spatial ? 1 : 0);
    return m;
  }

  @Test void horizontalControl() {
    var m = pair("FCl", false);
    var c = new Canonizer(m);
    var p = new IDCodeParser(false);
    var data = c.getEncodedCoordinates(false);
    var read = p.getCompactMolecule(c.getIDCode(), data);
    assertFalse(p.coordinatesAre3D(c.getIDCode(), data));
    assertFalse(p.coordinatesAreAbsolute(data));
    assertEquals(1.5, read.getAverageBondLength(), 1e-12);
    assertEquals(read.getAtomY(0), read.getAtomY(1));
    assertEquals(c.getIDCode(), read.getIDCode());
  }

  @Test void separateCoordinates() throws Exception {
    var c = new Canonizer(pair("FCl", false));
    var p = new IDCodeParser(false);
    var xyz = new Coordinates[] {new Coordinates(), new Coordinates()};
    p.parseCoordinates(bytes(c.getEncodedCoordinates(false)), 0, p.getCompactMolecule(c.getIDCode()), xyz);
    double length = xyz[0].distance(xyz[1]);
    if (PIN) {
      assertTrue(length < 1.4 && length > 1.2);
      assertTrue(xyz[1].y < 0);
    } else {
      assertEquals(1.5, length, 1e-12);
      assertEquals(0, xyz[1].y);
    }
    int mismatches = 0, runs = 0;
    for (boolean spatial : new boolean[] {false, true})
      for (boolean absolute : new boolean[] {false, true})
        for (int bits : new int[] {8, 12, 16})
          for (var m : new StereoMolecule[] {ring(spatial), pair("FCl", spatial), pair("[Na+].[Cl-]", spatial),
              pair("[H]F", spatial), tetra(spatial), pair("CO", spatial)}) {
            var can = new Canonizer(m, spatial ? Canonizer.COORDS_ARE_3D : 0);
            String id = can.getIDCode();
            String data = can.getEncodedCoordinates(absolute, m.getAtomCoordinates(), bits);
            assertFalse(data.isEmpty());
            var mol = p.getCompactMolecule(id, data);
            assertEquals(spatial, p.coordinatesAre3D(id, data));
            assertEquals(absolute, p.coordinatesAreAbsolute(data));
            var target = new Conformer(mol);
            int count = data.startsWith("#") ? mol.getAllAtoms() : mol.getAtoms();
            var expected = new Conformer(mol);
            for (int iteration = 0; iteration < 2; iteration++) {
              if (iteration == 1)
                for (Coordinates a : target.getCoordinates()) a.set(9, 8, 7);
              p.parseCoordinates(bytes("xx" + data), 2, mol, target.getCoordinates());
              double max = 0;
              for (int i = 0; i < count; i++) {
                max = Math.max(max, expected.getCoordinates(i).distance(target.getCoordinates(i)));
                assertEquals(0, expected.getCoordinates(i).distance(mol.getAtomCoordinates(i)));
              }
              assertTrue(Double.isFinite(max));
              if (max > 1e-12) mismatches++;
              runs++;
            }
          }
    assertEquals(144, runs);
    assertEquals(PIN ? 126 : 0, mismatches);
  }

  private static StereoMolecule ring(boolean spatial) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42L);
    var m = parser.parseMolecule("C1[C@H](Cl)C[C@@H](Cl)CC1");
    if (spatial) m.setAtomZ(0, 0.5);
    return m;
  }

  private static StereoMolecule tetra(boolean spatial) {
    var m = new SmilesParser().parseMolecule("F[C@](Cl)(Br)I");
    if (spatial) {
      m.getAtomCoordinates(1).set(0, 0, 0);
      m.getAtomCoordinates(0).set(1, 1, 1);
      m.getAtomCoordinates(2).set(-1, -1, 1);
      m.getAtomCoordinates(3).set(-1, 1, -1);
      m.getAtomCoordinates(4).set(1, -1, -1);
      m.setParitiesValid(0);
    }
    return m;
  }
}
