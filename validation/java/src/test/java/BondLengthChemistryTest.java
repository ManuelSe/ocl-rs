import static com.actelion.research.chem.conf.BondLengthSet.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.BondLengthSet;
import java.util.*;
import org.junit.jupiter.api.Test;

class BondLengthChemistryTest {
  private static StereoMolecule parse(String smiles) {
    return new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule(smiles);
  }

  // Independent endpoint assignment from the structure, then a table row from the raw COD file.
  private record Atom(int z, int pi, int degree) {
    int key(int precision) {
      int p =
          switch (z) {
            case 5, 6, 7, 8, 15, 16 -> precision == 0 ? 3 : pi;
            default -> 0;
          };
      return 32 * z + 8 * p + (precision == 2 ? degree : 7);
    }
  }

  private record Entry(
      int order, Atom a, Atom b, int precision, int row, float length, float sigma, int count) {
    int key(int precision) {
      int x = a.key(precision), y = b.key(precision);
      return (order * 4096 + Math.min(x, y)) * 4096 + Math.max(x, y);
    }

    void verify(StereoMolecule m, BondLengthSet cache, int i) {
      for (int p = 0; p <= 2; p++) assertEquals(key(p), getBondID(m, i, p));
      assertEquals(precision == 2 ? row : -1, getBondIndex(m, i, true));
      assertEquals(row, getBondIndex(m, i));
      assertEquals(row, getBondIndex(m, i, false));
      assertEquals(length, lookupBondLength(m, i));
      assertEquals(length, cache.getLength(i));
      assertEquals(sigma, cache.getStdDev(i));
      assertEquals((float) count, getBondCount(row));
    }
  }

  @Test
  void chemicalExamples() {
    var c = new Atom(6, 0, 1);
    var ch = new Atom(6, 1, 1);
    var sp = new Atom(6, 2, 1);
    var ar = new Atom(6, 1, 2);
    var o = new Atom(8, 1, 1);
    var h = new Atom(1, 0, 1);
    var acid = new Atom(6, 1, 3);
    var hydroxyl = new Atom(8, 0, 1);
    var b = new Atom(5, 1, 2);
    var n = new Atom(7, 0, 2);
    var examples =
        Map.ofEntries(
            Map.entry("CC", List.of(new Entry(1, c, c, 2, 4937, 1.5229f, .021385f, 52))),
            Map.entry("C=C", List.of(new Entry(2, ch, ch, 1, 5971, 1.3395f, .07656f, 66254))),
            Map.entry("C#C", List.of(new Entry(3, sp, sp, 2, 6161, 1.1759f, .026207f, 5))),
            Map.entry(
                "C#N",
                List.of(new Entry(3, sp, new Atom(7, 2, 1), 2, 6163, 1.1179f, .070532f, 10))),
            Map.entry(
                "O=C=O",
                Collections.nCopies(
                    2, new Entry(2, new Atom(6, 2, 2), o, 2, 5986, 1.1631f, .039923f, 67))),
            Map.entry(
                "[H]O[H]",
                Collections.nCopies(
                    2, new Entry(1, h, new Atom(8, 0, 0), 2, 4747, .85384f, .091431f, 24666))),
            Map.entry(
                "[2H]O", List.of(new Entry(1, h, hydroxyl, 2, 4748, .83989f, .072773f, 71993))),
            Map.entry(
                "CC(=O)O",
                List.of(
                    new Entry(1, c, acid, 2, 4942, 1.5034f, .015856f, 73834),
                    new Entry(2, acid, o, 2, 5957, 1.2156f, .018435f, 153310),
                    new Entry(1, acid, hydroxyl, 2, 5182, 1.3263f, .039764f, 46699))),
            Map.entry(
                "CB=N",
                List.of(
                    new Entry(1, c, b, 0, 4923, 1.6163f, .065832f, 14168),
                    new Entry(2, b, new Atom(7, 1, 1), -1, -1, .85f + .71f, .1f, 0))),
            Map.entry(
                "c1ccccc1",
                Collections.nCopies(6, new Entry(8, ar, ar, 2, 6184, 1.3816f, .020101f, 801664))),
            Map.entry(
                "c1cc[nH]c1",
                List.of(
                    new Entry(9, ar, ar, 2, 6233, 1.4102f, .030535f, 7812),
                    new Entry(10, ar, ar, 2, 6309, 1.3502f, .025029f, 10792),
                    new Entry(9, ar, n, 2, 6235, 1.3568f, .020063f, 3593),
                    new Entry(9, ar, n, 2, 6235, 1.3568f, .020063f, 3593),
                    new Entry(10, ar, ar, 2, 6309, 1.3502f, .025029f, 10792),
                    new Entry(1, h, n, 2, 4740, .87229f, .046671f, 65260))));
    for (var example : examples.entrySet()) {
      var m = parse(example.getKey());
      var cache = new BondLengthSet(m);
      assertEquals(example.getValue().size(), m.getAllBonds());
      for (int i = 0; i < m.getAllBonds(); i++) example.getValue().get(i).verify(m, cache, i);
      // Length estimates are properties of the graph. Replace every Cartesian coordinate.
      for (int i = 0; i < m.getAllAtoms(); i++) m.getAtomCoordinates(i).set(i * 10, -i * 3, i * i);
      var moved = new BondLengthSet(m);
      for (int i = 0; i < m.getAllBonds(); i++) example.getValue().get(i).verify(m, moved, i);
    }
    float single = lookup("CC"),
        dbl = lookup("C=C"),
        triple = lookup("C#C"),
        aromatic = lookup("c1ccccc1");
    assertTrue(triple < dbl && dbl < aromatic && aromatic < single);
  }

  private static float lookup(String smiles) {
    var m = parse(smiles);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return lookupBondLength(m, 0);
  }

  @Test
  void chargedAromaticPi() {
    for (String smiles : List.of("[CH-]1C=CC=C1", "[CH+]1C=CC=CC=C1")) {
      var m = parse(smiles);
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(0, m.getAtomPi(0));
      assertEquals(1, getAtomPi(m, 0));
      assertEquals(0, getAtomPi(m, m.getAtoms()));
      for (int i = 0; i < m.getBonds(); i++) {
        assertEquals(6184, getBondIndex(m, i, true));
        assertEquals(1.3816f, lookupBondLength(m, i));
      }
    }
  }

  @Test
  void fallbackAndMutation() {
    // Pyykkö radii for He and Og, then a pseudoatom beyond the available element data.
    int[] labels = {2, 118, 143};
    float[] radii = {.46f, 1.57f, 1.8f}, uncertainty = {.05f, .05f, .125f};
    for (int i = 0; i < labels.length; i++)
      for (int j = 0; j < labels.length; j++) {
        var m = new StereoMolecule();
        m.addBond(m.addAtom(labels[i]), m.addAtom(labels[j]), Molecule.cBondTypeSingle);
        var cache = new BondLengthSet(m);
        assertEquals(-1, getBondIndex(m, 0));
        assertEquals(radii[i] + radii[j], getBondLengthFromCovalentRadii(m, 0));
        assertEquals(radii[i] + radii[j], cache.getLength(0));
        assertEquals(uncertainty[i] + uncertainty[j], getStdDevFromCovalentRadii(m, 0));
        assertEquals(uncertainty[i] + uncertainty[j], cache.getStdDev(0));
      }
    var m = parse("CC");
    var before = new BondLengthSet(m);
    m.setBondType(0, Molecule.cBondTypeDouble);
    var after = new BondLengthSet(m);
    assertEquals(1.5229f, before.getLength(0));
    assertEquals(.021385f, before.getStdDev(0));
    assertEquals(1.3395f, after.getLength(0));
    assertEquals(.07656f, after.getStdDev(0));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> after.getLength(1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> before.getStdDev(-1));
    assertThrows(NullPointerException.class, () -> new BondLengthSet(null));
  }
}
