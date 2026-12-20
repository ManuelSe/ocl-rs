import static com.actelion.research.chem.io.pdb.parser.StructureAssembler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.calc.AminoAcids;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbAuditTest {
  private static String line(
      boolean het,
      int serial,
      String name,
      String alt,
      String res,
      String chain,
      int seq,
      String ins,
      double x,
      double y,
      double z,
      double occupancy,
      String element) {
    String record =
        String.format(
            Locale.ROOT,
            "%-6s%5d %4s%1s%3s %s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ",
            het ? "HETATM" : "ATOM",
            serial,
            name,
            alt,
            res,
            chain,
            seq,
            ins,
            x,
            y,
            z,
            occupancy,
            18.,
            element);
    assertEquals(80, record.length());
    assertEquals(element, record.substring(76, 78).trim());
    return record + "\n";
  }

  private static String gly() {
    return line(false, 1, " N  ", "", "GLY", "A", 7, "", 0, 0, 1, 1, "N")
        + line(false, 2, " CA ", "", "GLY", "A", 7, "", 1.45, 0, 1, 1, "C")
        + line(false, 3, " C  ", "", "GLY", "A", 7, "", 2, 1.4, 1, 1, "C")
        + line(false, 4, " O  ", "", "GLY", "A", 7, "", 1.25, 2.4, 1, 1, "O")
        + line(false, 5, " OXT", "", "GLY", "A", 7, "", 3.25, 1.5, 1, 1, "O")
        + "TER       6      GLY A   7\n";
  }

  private static String solvent() {
    return line(true, 11, " O  ", "", "HOH", "A", 22, "", -12, 5, -2, 1, "O");
  }

  private static String ligand(boolean alt) {
    return line(true, 7, " C1 ", "", "MOH", "B", 123, "", 10, 1.5, 1, 1, "C")
        + line(
            true,
            8,
            " O1 ",
            alt ? "A" : "",
            "MOH",
            "B",
            123,
            "",
            11.425,
            1.5,
            1,
            alt ? 0.75 : 1,
            "O")
        + (alt ? line(true, 9, " O1 ", "B", "MOH", "B", 123, "", 10, 2.925, 1, 0.25, "O") : "");
  }

  private static String bonds() {
    return "CONECT    7    8\nCONECT    8    7\n";
  }

  private static PDBFileEntry read(String input) throws Exception {
    return new PDBFileParser().parse(new BufferedReader(new StringReader(input + "END\n")));
  }

  private static int serial(Molecule3D m, int n) {
    int found = -1;
    for (int i = 0; i < m.getAllAtoms(); i++)
      if (m.getAtomSequence(i) == n) {
        assertEquals(-1, found, "duplicate serial");
        found = i;
      }
    assertTrue(found >= 0, "missing serial " + n);
    return found;
  }

  @Test
  void fixedColumns() throws Exception {
    var input =
        "SEQRES   1 A    1  GLY\n"
            + gly()
            + line(true, 99999, "CA  ", "", "CA", "Z", 9999, "B", -12.5, 10.125, -3.75, .5, "CA");
    for (String s : List.of(input, input.replace("\n", "\r\n"))) {
      var entry = read(s);
      assertTrue(entry.isEnd());
      assertEquals(List.of("GLY"), entry.getSEQRES());
      var records = entry.getAtomRecords();
      assertEquals(6, records.size());
      assertEquals("CA", records.get(1).getLabelAtomName());
      assertEquals(6, records.get(1).getAtomicNo());
      assertFalse(records.get(1).isHetAtom());
      assertTrue(records.get(4).isTerminalC());
      var ion = records.get(5);
      assertTrue(ion.isHetAtom());
      assertEquals(20, ion.getAtomicNo());
      assertEquals("CA", ion.getLabelAtomName());
      assertEquals("Z", ion.getChainID());
      assertEquals(99999, ion.getSerialId());
      assertEquals(9999, ion.getAuthSeqID());
      assertEquals(9999, ion.getLabelSeqID());
      assertEquals("B", ion.getInsertionCode());
      assertEquals(.5, ion.getOccupancy());
      assertEquals(-12.5, ion.getX());
      assertEquals(-10.125, ion.getY());
      assertEquals(3.75, ion.getZ());
      assertEquals("CA 9999B Z", ion.getGroupName());
    }
    String broken = gly().replace("   0.000", " invalid");
    assertThrows(NumberFormatException.class, () -> read(broken));
  }

  @Test
  void backboneControl() throws Exception {
    var e = read(gly());
    var r = e.getAtomRecords();
    assertEquals(5, r.size());
    assertEquals("O", r.get(3).getLabelAtomName());
    assertEquals("OXT", r.get(4).getLabelAtomName());
    assertEquals(5, r.get(4).getSerialId());
    assertEquals(3.25, r.get(4).getX());
    var m = e.extractMols().get(PROTEIN_GROUP).get(0);
    m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    assertEquals(5, m.getAllAtoms());
    assertEquals(4, m.getAllBonds());
    assertEquals(1, m.getBondOrder(m.getBond(serial(m, 1), serial(m, 2))));
    assertEquals(1, m.getBondOrder(m.getBond(serial(m, 2), serial(m, 3))));
    assertEquals(7, m.getResSequence(serial(m, 2)));
    assertEquals("A", m.getAtomChainId(serial(m, 2)));
  }

  @Test
  void terminalOxygen() throws Exception {
    var e = read(gly());
    for (var m :
        List.of(
            AminoAcids.createResidue("GLY", e.getAtomRecords()),
            e.extractMols().get(PROTEIN_GROUP).get(0))) {
      m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
      int carbon = serial(m, 3);
      int count = 0, orderSum = 0;
      for (int i = 0; i < m.getAllAtoms(); i++)
        if (m.getAtomicNo(i) == 8) {
          count++;
          int order = m.getBondOrder(m.getBond(carbon, i));
          assertTrue(order == 1 || order == 2);
          orderSum += order;
          // pdb-001. The two template oxygens are both populated from O.
          boolean terminal = false;
          assertEquals(terminal ? "OXT" : "O", m.getAtomName(i));
          assertEquals(terminal ? 5 : 4, m.getAtomSequence(i));
          assertEquals(terminal ? 3.25 : 1.25, m.getAtomX(i));
          assertEquals(terminal ? -1.5 : -2.4, m.getAtomY(i));
          assertEquals(-1, m.getAtomZ(i));
        }
      assertEquals(2, count);
      assertEquals(3, orderSum);
    }
  }

  private static void methanol(Molecule3D m) {
    m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    assertEquals(2, m.getAllAtoms());
    int c = serial(m, 7), o = serial(m, 8);
    assertEquals(6, m.getAtomicNo(c));
    assertEquals(8, m.getAtomicNo(o));
    assertEquals(11.425, m.getAtomX(o));
    assertEquals(-1.5, m.getAtomY(o));
    assertEquals(-1, m.getAtomZ(o));
    assertEquals(1, m.getAllBonds());
    assertEquals(1, m.getBondOrder(m.getBond(c, o)));
  }

  @Test
  void complexControl() throws Exception {
    var e = read(gly() + ligand(false) + solvent() + bonds());
    for (var groups : List.of(e.extractMols(), e.extractMols(false, false))) {
      for (String key : List.of(PROTEIN_GROUP, LIGAND_GROUP, SOLVENT_GROUP))
        assertEquals(1, groups.get(key).size());
      methanol(groups.get(LIGAND_GROUP).get(0));
      var water = groups.get(SOLVENT_GROUP).get(0);
      assertEquals(1, water.getAllAtoms());
      assertEquals(8, water.getAtomicNo(serial(water, 11)));
    }
  }

  private static Molecule3D build(List<AtomRecord> records, boolean includeAll) {
    var residue = new Residue(false, false, includeAll, records.get(0));
    residue.addAtom(records.get(1));
    residue.addAtom(records.get(2));
    residue.build();
    return residue.getMolecule();
  }

  @Test
  void alternateControl() throws Exception {
    var r = read(ligand(true)).getAtomRecords();
    assertEquals(3, r.size());
    assertEquals("", r.get(0).getLabelAltID());
    assertEquals("A", r.get(1).getLabelAltID());
    assertEquals("B", r.get(2).getLabelAltID());
    assertEquals(.75, r.get(1).getOccupancy());
    assertEquals(.25, r.get(2).getOccupancy());
    var all = build(r, true);
    assertEquals(3, all.getAllAtoms());
    assertEquals(-2.925, all.getAtomY(serial(all, 9)));
  }

  @Test
  void partialAlternate() throws Exception {
    var r = read(ligand(true)).getAtomRecords();
    var assembled = read(gly() + ligand(true) + bonds()).extractMols().get(LIGAND_GROUP).get(0);
    // pdb-002. Only records matching the first location, even blank, survive.
    assertEquals(1, assembled.getAllAtoms());
    assertEquals(0, assembled.getAllBonds());
    for (String shared : List.of("", ".", "?")) {
      var c =
          new AtomRecord(true, 7, "C1", shared, 123, "MOH", "B", 123, "", 10, -1.5, -1, 1, 18, "C");
      for (var group : List.of(List.of(c, r.get(1), r.get(2)), List.of(r.get(1), r.get(2), c))) {
        var m = build(group, false);
        assertEquals(1, m.getAllAtoms());
        assertEquals(group.get(0).getSerialId(), m.getAtomSequence(0));
      }
    }
  }

  @Test
  void templateControl() {
    for (String name :
        "ala arg asn asp gln glu gly his ile leu lys met phe pro ser thr trp tyr val".split(" ")) {
      var t = AminoAcids.getStructure(name);
      assertNotNull(t, name);
      assertSame(t, AminoAcids.getStructure(name.toUpperCase(Locale.ROOT)));
    }
    assertNull(AminoAcids.getStructure("unknown"));
  }

  @Test
  void cysteineTemplate() {
    // pdb-003. The Cys key cannot be found by lowercase lookup.
    for (String label : List.of("CYS", "Cys", "cys")) {
      var t = AminoAcids.getStructure(label);
      assertNull(t);
    }
  }

  @Test
  void glycinePair() throws Exception {
    String first = gly().substring(0, gly().indexOf("ATOM      5"));
    // The first residue has no OXT record. Its C to the following N is 1.33 angstrom.
    String second =
        line(false, 5, " N  ", "", "GLY", "A", 8, "", 3.33, 1.4, 1, 1, "N")
            + line(false, 6, " CA ", "", "GLY", "A", 8, "", 4, 2.68, 1, 1, "C")
            + line(false, 7, " C  ", "", "GLY", "A", 8, "", 5.5, 2.55, 1, 1, "C")
            + line(false, 8, " O  ", "", "GLY", "A", 8, "", 6, 1.4, 1, 1, "O")
            + line(false, 9, " OXT", "", "GLY", "A", 8, "", 6.25, 3.53, 1, 1, "O")
            + "TER      10      GLY A   8\n";
    var m = read(first + second).extractMols().get(PROTEIN_GROUP).get(0);
    m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    assertEquals(9, m.getAllAtoms());
    assertEquals(8, m.getAllBonds());
    int peptide = m.getBond(serial(m, 3), serial(m, 5));
    assertTrue(peptide >= 0);
    assertEquals(1, m.getBondOrder(peptide));
    assertEquals(2, m.getBondOrder(m.getBond(serial(m, 3), serial(m, 4))));
    assertEquals(8, m.getResSequence(serial(m, 5)));
  }

  @Test
  void fullConformerControl() throws Exception {
    var a = read(ligand(true)).getAtomRecords();
    for (String shared : List.of("", ".", "?")) {
      var c =
          new AtomRecord(true, 7, "C1", shared, 123, "MOH", "B", 123, "", 10, -1.5, -1, 1, 18, "C");
      var m = build(List.of(c, a.get(1), a.get(2)), true);
      assertEquals(3, m.getAllAtoms());
      assertEquals(6, m.getAtomicNo(serial(m, 7)));
    }
    String full = ligand(true).replace(" C1  MOH", " C1 AMOH");
    var m = build(read(full).getAtomRecords(), false);
    assertEquals(2, m.getAllAtoms());
    assertEquals(6, m.getAtomicNo(serial(m, 7)));
    assertEquals(8, m.getAtomicNo(serial(m, 8)));
  }
}
