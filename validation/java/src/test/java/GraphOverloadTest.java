import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.coords.CoordinateInventor;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class GraphOverloadTest {
  private static StereoMolecule chain() {
    var m = new StereoMolecule();
    m.addAtom("N");
    m.addAtom(4.25, -2.5);
    m.addAtom(5.5, -1.25, 1.75);
    m.addAtom("O");
    m.addAtom(6);
    for (int i = 0; i < 4; i++) m.addBond(i, i + 1, Molecule.cBondTypeSingle);
    m.setAtomMass(2, 13);
    for (int i = 0; i < 5; i++) m.setAtomMapNo(i, 7 + i, false);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test void insertionAndRanges() {
    var m = chain();
    assertEquals(-1, m.addAtom("InvalidElement"));
    assertEquals(5, m.getAllAtoms());
    assertEquals(4.25, m.getAtomX(1));
    assertEquals(-2.5, m.getAtomY(1));
    assertEquals(0, m.getAtomZ(1));
    assertEquals(1.75, m.getAtomZ(2));
    int[] elements = {7, 6, 6, 8, 6};
    for (int start = 0; start < 5; start++) {
      for (int end = start + 1; end <= 5; end++) {
        var dst = new StereoMolecule();
        dst.addAtom(18);
        var map = dst.addMolecule(m, start, end, start, end - 1, true);
        dst.ensureHelperArrays(Molecule.cHelperCIP);
        assertEquals(1 + end - start, dst.getAllAtoms());
        assertEquals(end - start - 1, dst.getAllBonds());
        assertEquals(18, dst.getAtomicNo(0));
        for (int i = start; i < end; i++) {
          int a = i - start + 1;
          assertEquals(a, map[i]);
          assertEquals(elements[i], dst.getAtomicNo(a));
          assertEquals(i == 2 ? 13 : 0, dst.getAtomMass(a));
          assertEquals(7 + i, dst.getAtomMapNo(a));
          if (i > start) assertTrue(dst.getBond(a - 1, a) >= 0);
        }
        if (start == 0) {
          var prefix = new StereoMolecule();
          prefix.addAtom(18);
          assertArrayEquals(map, prefix.addMolecule(m, end, end - 1));
          assertEquals(dst.getIDCode(), prefix.getIDCode());
        }
      }
    }
  }

  @Test void queryAndDirection() {
    var m = chain();
    m.setAtomList(0, new int[] {8, 7});
    assertArrayEquals(new int[] {7, 8}, m.getAtomList(0));
    m.setAtomList(1, new int[] {9, 17}, true);
    assertTrue((m.getAtomQueryFeatures(1) & Molecule.cAtomQFAny) != 0);
    m.setAtomQueryFeature(4, Molecule.cAtomQFExcludeGroup, true);
    for (boolean include : new boolean[] {false, true}) {
      var dst = new StereoMolecule();
      dst.addMolecule(m, 5, 4, include);
      assertTrue(dst.isFragment());
      assertEquals(include ? 5 : 4, dst.getAllAtoms());
      assertEquals(include ? 4 : 3, dst.getAllBonds());
      assertArrayEquals(new int[] {9, 17}, dst.getAtomList(1));
    }
    for (int type : new int[] {Molecule.cBondTypeUp, Molecule.cBondTypeDown}) {
      m.setBondType(2, type);
      assertTrue(m.isStereoBond(2));
      assertTrue(m.isStereoBond(2, 2));
      assertFalse(m.isStereoBond(2, 3));
      assertFalse(m.isStereoBond(1, 1));
    }
  }

  @Test void everyDeletionSubset() {
    for (int mask = 0; mask < 32; mask++) {
      var a = chain();
      var b = chain();
      var removed = new boolean[5];
      var indices = new int[Integer.bitCount(mask)];
      int[] atoms = new int[5], bonds = new int[4];
      int kept = 0, links = 0, k = indices.length;
      for (int i = 0; i < 5; i++) {
        removed[i] = (mask & (1 << i)) != 0;
        if (removed[i]) indices[--k] = i;
        atoms[i] = removed[i] ? -1 : kept++;
        if (i > 0) bonds[i - 1] = removed[i] || removed[i - 1] ? -1 : links++;
      }
      assertArrayEquals(bonds, a.getDeleteAtomsBondMap(removed));
      assertArrayEquals(mask == 0 ? null : atoms, a.deleteAtoms(removed));
      assertArrayEquals(mask == 0 ? null : atoms, b.deleteAtoms(indices));
      assertEquals(kept, a.getAllAtoms());
      assertEquals(links, b.getAllBonds());
      assertEquals(a.getIDCode(), b.getIDCode());
      for (int i = 0; i < 5; i++)
        if (!removed[i]) assertEquals(7 + i, b.getAtomMapNo(atoms[i]));
    }
  }

  @Test void virtualCuts() {
    var m = chain();
    for (int mask = 0; mask < 16; mask++) {
      var ignored = new boolean[4];
      var expected = new int[5];
      for (int i = 0; i < 4; i++) {
        ignored[i] = (mask & (1 << i)) != 0;
        expected[i + 1] = expected[i] + (ignored[i] ? 1 : 0);
      }
      var actual = new int[5];
      assertEquals(1 + Integer.bitCount(mask), m.getFragmentNumbers(actual, ignored, false));
      assertArrayEquals(expected, actual);
      assertEquals(1, m.getFragmentNumbers(actual, false, false));
      assertArrayEquals(new int[5], actual);
    }
  }

  @Test void coordinateEncodings() {
    var m = new SmilesParser().parseMolecule("CCO".getBytes(StandardCharsets.US_ASCII));
    var can = new Canonizer(m);
    String id = can.getIDCode();
    assertEquals(id, new IDCodeParser(CoordinateInventor.MODE_DEFAULT).getCompactMolecule(id).getIDCode());
    var xyz = Arrays.stream(m.getAtomCoordinates()).limit(3).map(Coordinates::new).toArray(Coordinates[]::new);
    for (boolean absolute : new boolean[] {false, true}) {
      can.invalidateCoordinates();
      var standard = can.getEncodedCoordinates(absolute);
      can.invalidateCoordinates();
      assertEquals(standard, can.getEncodedCoordinates(absolute, xyz));
      can.invalidateCoordinates();
      assertEquals(standard, can.getEncodedCoordinates(absolute, xyz, 8));
      var shifted = Arrays.stream(xyz).map(c -> new Coordinates(c.x + 10, c.y - 8, 0)).toArray(Coordinates[]::new);
      can.invalidateCoordinates();
      assertEquals(!absolute, standard.equals(can.getEncodedCoordinates(absolute, shifted)));
      assertEquals(id, can.getIDCode());
    }
  }
}
