import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.*;
import com.actelion.research.util.Pipeline;
import java.util.List;
import org.junit.jupiter.api.Test;

class BondSelectionHydrogenTest {
  private static final boolean PIN = true;

  private static StereoMolecule ethanol(int isotope, int helper) {
    var m = new StereoMolecule();
    int c1 = m.addAtom(6), c2 = m.addAtom(6), o = m.addAtom(8);
    m.addBond(c1, c2, cBondTypeSingle);
    m.addBond(c2, o, cBondTypeSingle);
    if (isotope >= 0) {
      int h = m.addAtom(1);
      if (isotope > 0) m.setAtomMass(h, isotope);
      m.addBond(o, h, cBondTypeSingle);
    }
    m.ensureHelperArrays(helper);
    return m;
  }

  private static BitArray128 bits(int... bonds) {
    var mask = new BitArray128();
    for (int b : bonds) mask.setBit(b);
    return mask;
  }

  private static void verifyCO(StereoMolecule frag, boolean wildcard) {
    frag.ensureHelperArrays(cHelperNeighbours);
    assertEquals(wildcard ? 3 : 2, frag.getAllAtoms());
    assertEquals(wildcard ? 2 : 1, frag.getAllBonds());
    assertEquals(6, frag.getAtomicNo(0));
    assertEquals(8, frag.getAtomicNo(1));
    assertEquals(1, frag.getBondOrder(frag.getBond(0, 1)));
    assertEquals(0, frag.getAtomQueryFeatures(1));
    if (wildcard) {
      assertNotEquals(-1, frag.getBond(0, 2));
      assertEquals(-1, frag.getBond(1, 2));
      assertEquals(cAtomQFAny, frag.getAtomQueryFeatures(2) & cAtomQFAny);
    }
  }

  private static void selection(StereoMolecule m) {
    var v = new BondVector2IdCode(m);
    var select = bits(m.getBond(1, 2));
    verifyCO(v.getFragment(select).getMol(), false);
    verifyCO(v.getFragment(select, true).getMol(), true);
    assertEquals(
        new BondVector2IdCode(ethanol(-1, cHelperRings)).getFragmentIdCode(select),
        v.getFragmentIdCode(select));
    var code = v.getFragmentIdCodeCarbonSkeleton(select);
    var skeleton = new IDCodeParser().getCompactMolecule(code);
    assertEquals(2, skeleton.getAllAtoms());
    assertEquals(6, skeleton.getAtomicNo(0));
    assertEquals(6, skeleton.getAtomicNo(1));
  }

  @Test
  void plainHydrogen() {
    for (int level : new int[] {cHelperRings, cHelperParities, cHelperCIP, cHelperAll}) {
      var m = ethanol(0, level);
      assertEquals(2, m.getBonds());
      assertEquals(3, m.getAllBonds());
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> selection(m));
      else selection(m);
      assertEquals(4, m.getAllAtoms());
      assertEquals(3, m.getAllBonds());
      assertEquals(1, m.getAtomicNo(3));
    }
  }

  @Test
  void ordinaryAndIsotopic() {
    selection(ethanol(-1, cHelperRings));
    for (int mass : new int[] {2, 3}) {
      var m = ethanol(mass, cHelperCIP);
      assertEquals(3, m.getBonds());
      var d = new BondVector2IdCode(m).getFragment(bits(m.getBond(2, 3))).getMol();
      assertEquals(2, d.getAllAtoms());
      assertEquals(1, d.getAllBonds());
      assertEquals(8, d.getAtomicNo(0));
      assertEquals(1, d.getAtomicNo(1));
      assertEquals(mass, d.getAtomMass(1));
    }
  }

  @Test
  void worker() {
    for (int hydrogen : new int[] {-1, 0}) {
      var m = ethanol(hydrogen, cHelperCIP);
      var in = new Pipeline<IBitArray>(List.of(bits(0), bits(1)));
      var out = new Pipeline<FragmentDefinedByBondsIdCode>();
      var worker = new RunBondVector2IdCode(m);
      worker.init(in, out);
      if (PIN && hydrogen == 0) {
        // The worker catches this exception per item and prints to stderr. The standalone example
        // independently checks both dropped results without emitting expected traces in the suite.
        var converter = new BondVector2IdCode(m);
        for (int i = 0; i < 2; i++) {
          var mask = bits(i);
          assertThrows(
              ArrayIndexOutOfBoundsException.class, () -> converter.getFragmentIdCode(mask));
        }
        continue;
      }
      worker.run();
      assertTrue(worker.isEndOfRunReached());
      assertTrue(in.wereAllDataFetched());
      out.setAllDataIn();
      var rows = out.pollAll();
      assertEquals(2, rows.size());
      for (int i = 0; i < 2; i++) {
        assertTrue(rows.get(i).getBitArray().isBitSet(i));
        assertEquals(1, rows.get(i).getBitsSet());
        var d = new IDCodeParser().getCompactMolecule(rows.get(i).getIdCode());
        assertEquals(1, d.getAllBonds());
        assertEquals(2, d.getAllAtoms());
        assertEquals(i == 0 ? 12 : 14, d.getAtomicNo(0) + d.getAtomicNo(1));
      }
    }
  }

  // Linked correction graphedit-003 is also required for wedge transfer.
  @Test
  void threonine() {
    for (boolean cip : new boolean[] {false, true}) {
      var parser = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
      parser.setRandomSeed(42);
      var m = parser.parseMolecule("N[C@@]([H])([C@@]([H])(O)C)C(=O)O");
      var ref = new SmilesParser().parseMolecule("N[C@@H]([C@@H](O)C)C(=O)O");
      assertEquals(ref.getIDCode(), m.getIDCode());
      m.invalidateHelperArrays(cHelperParities);
      m.ensureHelperArrays(cip ? cHelperCIP : cHelperRings);
      var all = new BitArray128();
      for (int i = 0; i < m.getBonds(); i++) all.setBit(i);
      var v = new BondVector2IdCode(m);
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> v.getFragment(all));
      else {
        var d = v.getFragment(all).getMol();
        d.setFragment(false);
        d.ensureHelperArrays(cHelperCIP);
        assertEquals(8, d.getAllAtoms());
        assertEquals(7, d.getAllBonds());
        assertEquals(ref.getIDCode(), d.getIDCode());
        for (int a : new int[] {1, 3}) assertEquals(cAtomCIPParitySorP, d.getAtomCIPParity(a));
      }
    }
  }
}
