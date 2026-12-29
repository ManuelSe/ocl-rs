import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.calc.AminoAcids;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class PdbResidueLocaleTest {
  private static final boolean PIN = true;

  private static String atom(int serial, String name, String code, double x) {
    String line =
        String.format(
            Locale.ROOT,
            "ATOM  %5d  %-3s %3s X%4dB   %8.3f%8.3f%8.3f%6.2f%6.2f           C  ",
            serial,
            name,
            code,
            -12,
            x,
            -1.25,
            2.75,
            1.0,
            13.);
    assertEquals(80, line.length());
    return line + "\n";
  }

  private static List<AtomRecord> pair(String code, double x) throws Exception {
    String input =
        atom(111, "CA", code, 0)
            + atom(112, "CB", code, x)
            + "TER     113      "
            + code
            + " X -12B\nEND\n";
    try (var reader = new BufferedReader(new StringReader(input))) {
      return new PDBFileParser().parse(reader).getAtomRecords();
    }
  }

  private static void check(Molecule3D m, double length, String code, int bonds) {
    assertNotNull(m);
    assertEquals(2, m.getAllAtoms());
    assertEquals(bonds, m.getAllBonds());
    if (bonds == 1) assertEquals(1, m.getBondOrder(0));
    Set<String> names = new HashSet<>();
    for (int i = 0; i < 2; i++) {
      String name = m.getAtomName(i);
      names.add(name);
      assertEquals(code, m.getAtomAmino(i));
      assertEquals(6, m.getAtomicNo(i));
      assertEquals("X", m.getAtomChainId(i));
      assertEquals(-12, m.getResSequence(i));
      assertEquals(name.equals("CA") ? 111 : 112, m.getAtomSequence(i));
      assertEquals(name.equals("CA") ? 0 : length, m.getAtomX(i));
      assertEquals(1.25, m.getAtomY(i));
      assertEquals(-2.75, m.getAtomZ(i));
    }
    assertEquals(Set.of("CA", "CB"), names);
  }

  private static void verify(String code, double length, boolean missed) throws Exception {
    var records = pair(code, length);
    assertEquals(2, records.size());
    var r = new Residue(true, true, false, records.get(0));
    assertEquals(-12, r.getResnum());
    assertEquals(code, r.getResname());
    assertEquals("B", r.getInsertionCode());
    assertEquals("X", r.getChainID());
    assertFalse(r.isTerminal());
    r.addAtom(records.get(1));
    assertTrue(r.isTerminal());
    r.build();
    check(r.getMolecule(), length, code, missed && length > 2 ? 0 : 1);
    var reversed = Map.of("CB", records.get(1), "CA", records.get(0));
    if (missed) {
      assertNull(AminoAcids.getStructure(code));
      assertNull(AminoAcids.createResidue(code, reversed));
      assertNull(AminoAcids.createResidue(code, records));
    } else {
      assertNotNull(AminoAcids.getStructure(code));
      check(AminoAcids.createResidue(code, reversed), length, code, 1);
      check(AminoAcids.createResidue(code, records), length, code, 1);
    }
    check(AminoAcids.createResidue(code.toLowerCase(Locale.ROOT), reversed), length, code, 1);
  }

  private static void run(boolean affected) throws Exception {
    Locale base = Locale.getDefault(),
        format = Locale.getDefault(Locale.Category.FORMAT),
        display = Locale.getDefault(Locale.Category.DISPLAY);
    try {
      for (String tag : List.of("en-US", "tr-TR", "az-AZ", "de-DE", "en-US")) {
        Locale.setDefault(Locale.forLanguageTag(tag));
        for (String code : affected ? List.of("ILE", "HIS") : List.of("ALA", "SER"))
          for (double d : new double[] {1.53, 2.4})
            verify(code, d, PIN && affected && (tag.startsWith("tr") || tag.startsWith("az")));
        assertNull(AminoAcids.createResidue("UNK", Map.of()));
        assertNull(AminoAcids.createResidue("UNK", List.of()));
      }
    } finally {
      Locale.setDefault(base);
      Locale.setDefault(Locale.Category.FORMAT, format);
      Locale.setDefault(Locale.Category.DISPLAY, display);
    }
  }

  @Test
  void unaffectedCodes() throws Exception {
    run(false);
  }

  @Test
  void fixedCodes() throws Exception {
    run(true);
  }
}
