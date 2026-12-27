import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import java.util.*;
import org.junit.jupiter.api.Test;

class ComponentExtractionTest {
  private static final boolean PIN = true;

  // Isolate extraction from recursive Molecule3D.clear() on older builds (molecule3d-001).
  // Every destination used here starts empty and is passed to extractFragment only once.
  private static final class Fresh extends Molecule3D {
    Fresh() {
      super(32, 32);
    }

    @Override
    public void clear() {
      assertEquals(0, getAllAtoms());
      assertEquals(0, getAllBonds());
    }
  }

  private static int atom(Molecule3D m, int element, int flags) {
    int i = m.addAtom(element);
    m.setAtomSequence(i, i + 1);
    m.setAtomName(i, "A" + i);
    m.setAtomFlags(i, flags);
    m.setPartialCharge(i, (i - 4) / 32.);
    m.setAtomMapNo(i, i + 1, false);
    m.setAtomX(i, i + .25);
    m.setAtomY(i, .5 - i);
    m.setAtomZ(i, i / 8.);
    return i;
  }

  private static Molecule3D chain(int n) {
    var m = new Molecule3D();
    for (int i = 0; i < n; i++) {
      atom(m, 6, LIGAND);
      if (i > 0) m.addBond(i - 1, i, cBondTypeSingle);
    }
    return m;
  }

  // Interleave a five-carbon chain, a six-site nitrile and a seven-membered ring.
  private static Molecule3D mixed() {
    var m = new Molecule3D();
    for (int i = 0; i < 5; i++) {
      atom(m, 6, LIGAND);
      atom(m, i == 0 ? 7 : 6, LIGAND);
      atom(m, 6, RIGID);
    }
    atom(m, 6, LIGAND);
    atom(m, 6, RIGID);
    atom(m, 6, RIGID);
    m.setAtomMass(1, 15);
    for (int i = 3; i < 15; i++) m.addBond(i - 3, i, i == 4 ? cBondTypeTriple : cBondTypeSingle);
    m.addBond(13, 15, cBondTypeSingle);
    m.addBond(14, 16, cBondTypeSingle);
    m.addBond(16, 17, cBondTypeSingle);
    m.addBond(17, 2, cBondTypeSingle);
    return m;
  }

  @Test
  void components() {
    var m = mixed();
    m.ensureHelperArrays(cHelperNeighbours);
    var seeds = new ArrayList<Integer>();
    assertArrayEquals(
        new int[] {1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 2, 3, 3},
        getAtomToGroups(m, seeds));
    assertEquals(List.of(0, 1, 2), seeds);
    assertEquals(
        List.of(
            List.of(0, 3, 6, 9, 12),
            List.of(1, 4, 7, 10, 13, 15),
            List.of(2, 5, 8, 11, 14, 16, 17)),
        getConnexComponents(m));
    var methane = chain(1);
    for (int i = 0; i < 4; i++) methane.addBond(0, methane.addAtom(1), cBondTypeSingle);
    methane.ensureHelperArrays(cHelperNeighbours);
    assertEquals(List.of(List.of(0)), getConnexComponents(methane));
    assertTrue(extractLigands(chain(0)).isEmpty());
    assertNull(extractFragments(null));
  }

  private static void site(Molecule3D m, int dest, int src, int flags) {
    assertEquals(src + 1, m.getAtomSequence(dest));
    assertEquals("A" + src, m.getAtomName(dest));
    assertEquals(flags, m.getAtomFlags(dest));
    assertEquals((src - 4) / 32., m.getPartialCharge(dest));
  }

  private static void checkPart(Molecule3D m, int flags, int... sites) {
    assertFalse(m.isFragment());
    assertEquals(sites.length, m.getAllAtoms());
    boolean ring = flags == RIGID;
    assertEquals(ring ? 7 : 5, m.getAllBonds());
    m.ensureHelperArrays(cHelperRings);
    for (int i = 0; i < sites.length; i++) {
      int j = sites[i];
      site(m, i, j, flags);
      assertEquals(j == 1 ? 7 : 6, m.getAtomicNo(i));
      assertEquals(j == 1 ? 15 : 0, m.getAtomMass(i));
      assertEquals(j + 1, m.getAtomMapNo(i));
      assertEquals(j + .25, m.getAtomX(i));
      assertEquals(.5 - j, m.getAtomY(i));
      assertEquals(j / 8., m.getAtomZ(i));
      assertEquals(ring, m.isRingAtom(i));
      if (i > 0) assertEquals(!ring && i == 1 ? 3 : 1, m.getBondOrder(m.getBond(i - 1, i)));
    }
    if (ring) assertTrue(m.getBond(0, 6) >= 0);
  }

  // I above, Br left, Cl below and CH2F toward the viewer give R.
  private static Molecule3D stereocentre(int wedge) {
    var m = new Molecule3D();
    int[] x = {0, 1, 0, -1, 0, 2}, y = {0, 0, 1, 0, -1, 0}, elements = {6, 6, 17, 35, 53, 9};
    for (int i = 0; i < 6; i++) {
      int a = m.addAtom(elements[i]);
      m.setAtomX(a, x[i]);
      m.setAtomY(a, y[i]);
      if (i > 0) m.addBond(i == 5 ? 1 : 0, a, i == 1 ? wedge : cBondTypeSingle);
    }
    m.addAtom(8); // separate one-atom component
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void componentExtraction() {
    for (int n = 0; n <= 8; n++) {
      var parts = extractFragments(chain(n));
      if (PIN) assertNull(parts);
      else {
        assertEquals(n > 5 ? 1 : 0, parts.size());
        if (n > 5) assertEquals(n, parts.getFirst().getAllAtoms());
      }
    }
    for (int mass : new int[] {0, 2, 3}) {
      var m = chain(5);
      int h = m.addAtom(1);
      m.setAtomMass(h, mass);
      m.addBond(4, h, cBondTypeSingle);
      var parts = extractFragments(m);
      if (PIN) assertNull(parts);
      else {
        assertEquals(mass == 0 ? 0 : 1, parts.size());
        if (mass != 0) assertEquals(mass, parts.getFirst().getAtomMass(5));
      }
    }
    for (int helper : new int[] {cHelperNone, cHelperNeighbours, cHelperCIP}) {
      var m = mixed();
      if (helper != cHelperNone) m.ensureHelperArrays(helper);
      var parts = extractFragments(m);
      if (PIN) assertNull(parts);
      else {
        assertEquals(2, parts.size());
        checkPart(parts.get(0), LIGAND, 1, 4, 7, 10, 13, 15);
        checkPart(parts.get(1), RIGID, 2, 5, 8, 11, 14, 16, 17);
        parts.getFirst().setAtomX(0, 999);
        assertEquals(1.25, m.getAtomX(1));
        checkPart(extractFragments(m).getFirst(), LIGAND, 1, 4, 7, 10, 13, 15);
      }
      assertEquals(18, m.getAllAtoms());
      assertEquals(16, m.getAllBonds());
    }
    for (int wedge : new int[] {cBondTypeUp, cBondTypeDown}) {
      var m = stereocentre(wedge);
      int expected = wedge == cBondTypeUp ? cAtomCIPParityRorM : cAtomCIPParitySorP;
      assertEquals(expected, m.getAtomCIPParity(0));
      var parts = extractFragments(m);
      if (PIN) assertNull(parts);
      else {
        assertEquals(1, parts.size());
        var q = parts.getFirst();
        q.ensureHelperArrays(cHelperCIP);
        assertEquals(expected, q.getAtomCIPParity(0));
        assertEquals(wedge, q.getBondType(q.getBond(0, 1)));
      }
    }
    var query = chain(6);
    query.setAtomicNo(5, 8);
    query.setAtomCharge(5, -1);
    query.setBondQueryFeature(1, cBondQFNotRing, true);
    query.addAtom(11);
    query.setAtomCharge(6, 1);
    var parts = extractFragments(query);
    if (PIN) assertNull(parts);
    else {
      assertEquals(1, parts.size());
      var q = parts.getFirst();
      assertTrue(q.isFragment());
      assertEquals(-1, q.getAtomCharge(5));
      assertEquals(cBondQFNotRing, q.getBondQueryFeatures(1));
    }
  }

  @Test
  void append() {
    var m = chain(5);
    m.setAtomicNo(1, 8);
    m.ensureHelperArrays(cHelperNeighbours);
    var out = chain(2);
    copyAtoms(m, out, List.of(4, 1, 2, 1, 4));
    assertEquals(5, out.getAllAtoms());
    assertEquals(2, out.getAllBonds());
    assertEquals(8, out.getAtomicNo(3));
    int[] expected = {0, 1, 4, 1, 2};
    for (int i = 0; i < expected.length; i++) site(out, i, expected[i], LIGAND);
    out.ensureHelperArrays(cHelperNeighbours);
    assertTrue(out.getBond(0, 1) >= 0);
    assertTrue(out.getBond(3, 4) >= 0);
    assertEquals(0, out.getConnAtoms(2));
    copyAtoms(m, out, List.of());
    assertEquals(5, out.getAllAtoms());
    assertEquals(5, m.getAllAtoms());
  }

  @Test
  void inducedSubsets() {
    var m = chain(5);
    m.addBond(0, 4, cBondTypeSingle);
    m.setBondType(2, cBondTypeDouble);
    m.ensureHelperArrays(cHelperNeighbours);
    for (int mask = 0; mask < 32; mask++) {
      var indices = new ArrayList<Integer>();
      for (int i = 0; i < 5; i++) if ((mask & (1 << i)) != 0) indices.add(i);
      for (int dir = 0; dir < 2; dir++) {
        if (dir == 1) Collections.reverse(indices);
        var a = new Fresh();
        var b = new Fresh();
        assertSame(a, extractFragment(m, a, indices));
        assertSame(
            b, extractFragment(m, b, indices.stream().mapToInt(Integer::intValue).toArray()));
        var c = new Molecule3D();
        copyAtoms(m, c, indices);
        for (var part : List.of(a, b, c)) {
          assertEquals(indices.size(), part.getAllAtoms());
          part.ensureHelperArrays(cHelperNeighbours);
          int edges = 0;
          for (int j = 0; j < indices.size(); j++) {
            int v = indices.get(j);
            site(part, j, v, LIGAND);
            for (int k = 0; k < j; k++) {
              int u = indices.get(k);
              int delta = Math.abs(u - v);
              int bond = part.getBond(j, k);
              if (delta == 1 || delta == 4) {
                edges++;
                assertTrue(bond >= 0);
                assertEquals((u + v) == 5 ? 2 : 1, part.getBondOrder(bond));
              } else assertEquals(-1, bond);
            }
          }
          assertEquals(edges, part.getAllBonds());
        }
      }
    }
  }

  @Test
  void copiedBonds() {
    // Literal type and numeric order form different domains in OCL.
    for (int[] pair :
        new int[][] {
          {cBondTypeSingle, 1},
          {cBondTypeDouble, 2},
          {cBondTypeTriple, 3},
          {cBondTypeUp, 1},
          {cBondTypeDown, 1},
          {cBondTypeCross, 2},
          {cBondTypeDelocalized, 1}
        }) {
      var m = chain(2);
      m.setAtomicNo(1, 7);
      m.setBondType(0, pair[0]);
      m.setBondForegroundHiliting(0, true);
      m.ensureHelperArrays(cHelperNeighbours);
      for (int first : new int[] {0, 1}) {
        var order = List.of(first, 1 - first);
        var append = chain(1);
        copyAtoms(m, append, order);
        var list = extractFragment(m, new Fresh(), order);
        var array = extractFragment(m, new Fresh(), new int[] {first, 1 - first});
        for (var part : List.of(append, list, array)) {
          int offset = part == append ? 1 : 0;
          assertEquals(1, part.getAllBonds());
          assertEquals(PIN ? pair[1] : pair[0], part.getBondType(0));
          assertEquals(PIN && pair[1] == 3 ? 0 : pair[1], part.getBondOrder(0));
          int from = PIN && part != append ? 1 : first;
          assertEquals(offset + from, part.getBondAtom(0, 0));
          assertEquals(offset + 1 - from, part.getBondAtom(1, 0));
          assertEquals(!PIN, part.isBondForegroundHilited(0));
        }
      }
      assertEquals(pair[0], m.getBondType(0));
      assertEquals(0, m.getBondAtom(0, 0));
    }
    // A coordination contact is copied by the bond-table method. Connectivity
    // and neighbour-based extraction continue to exclude order-zero links.
    var complex = new Molecule3D();
    complex.addBond(complex.addAtom(30), complex.addAtom(7), cBondTypeMetalLigand);
    complex.ensureHelperArrays(cHelperNeighbours);
    assertEquals(List.of(List.of(0), List.of(1)), getConnexComponents(complex));
    assertEquals(0, extractFragment(complex, new Fresh(), List.of(0, 1)).getAllBonds());
    var contact = new Molecule3D();
    copyAtoms(complex, contact, List.of(1, 0));
    assertEquals(1, contact.getAllBonds());
    assertEquals(PIN ? 0 : cBondTypeMetalLigand, contact.getBondType(0));
    assertEquals(0, contact.getBondOrder(0));

    // Metadata transport only. A carbon pair alone is not a stereogenic axis.
    var q = chain(2);
    q.setBondQueryFeature(0, cBondQFNotRing, true);
    q.setBondESR(0, cESRTypeOr, 2);
    var dest = chain(0);
    dest.setFragment(true);
    copyAtoms(q, dest, List.of(1, 0));
    assertEquals(PIN ? 0 : cBondQFNotRing, dest.getBondQueryFeatures(0));
    assertEquals(PIN ? cESRTypeAbs : cESRTypeOr, dest.getBondESRType(0));
    if (!PIN) assertEquals(2, dest.getBondESRGroup(0));
  }
}
