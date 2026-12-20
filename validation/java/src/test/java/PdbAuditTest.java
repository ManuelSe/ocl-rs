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
    templateRecords(true, true, false);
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
  void cysteineTemplate() throws Exception {
    cysteinePeptide();
    // pdb-003. The Cys key cannot be found by lowercase lookup.
    for (String label : List.of("CYS", "Cys", "cys")) {
      var t = AminoAcids.getStructure(label);
      assertNull(t);
    }
  }

  private static String nextGly() {
    return line(false, 5, " N  ", "", "GLY", "A", 8, "", 3.33, 1.4, 1, 1, "N")
        + line(false, 6, " CA ", "", "GLY", "A", 8, "", 4, 2.68, 1, 1, "C")
        + line(false, 7, " C  ", "", "GLY", "A", 8, "", 5.5, 2.55, 1, 1, "C")
        + line(false, 8, " O  ", "", "GLY", "A", 8, "", 6, 1.4, 1, 1, "O")
        + line(false, 9, " OXT", "", "GLY", "A", 8, "", 6.25, 3.53, 1, 1, "O")
        + "TER      10      GLY A   8\n";
  }

  @Test
  void glycinePair() throws Exception {
    String first = gly().substring(0, gly().indexOf("ATOM      5"));
    // The first residue has no OXT record. Its C to the following N is 1.33 angstrom.
    var m = read(first + nextGly()).extractMols().get(PROTEIN_GROUP).get(0);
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

  private static String cys(int base, double gap, boolean terminal, boolean oxt) {
    StringBuilder s = new StringBuilder();
    String chain = base == 0 ? "A" : "B";
    String[] names = {" N  ", " CA ", " CB ", " SG ", " C  ", " O  ", " OXT"};
    double[][] xyz = {
      {-2.58, -3.22, 1.14},
      {-1.80, -2.65, .08},
      {-1.80, -1.13, .08},
      {0, -1.13, .08},
      {-2.4, -3.24, -1.18},
      {-1.65, -3.6, -2.08},
      {-3.65, -3.34, -1.26}
    };
    for (int i = 0; i < (oxt ? 7 : 6); i++) {
      double x = xyz[i][0], y = xyz[i][1], z = xyz[i][2];
      // Half-turn around Z and translation keep the same handedness in chain B.
      if (base > 0) {
        x = gap - x;
        y = -2.26 - y;
      }
      s.append(
          line(
              false,
              base + i + 1,
              names[i],
              "",
              "CYS",
              chain,
              1,
              "",
              x,
              y,
              z,
              1,
              names[i].trim().substring(0, 1)));
    }
    if (terminal)
      s.append(String.format(Locale.ROOT, "TER   %5d      CYS %s   1\n", base + 8, chain));
    return s.toString();
  }

  private static Molecule3D protein(String fragment) throws Exception {
    var m = read(fragment).extractMols().get(PROTEIN_GROUP).get(0);
    m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    return m;
  }

  private static void checkCys(Molecule3D m, int base, double x, boolean oxt) {
    int sulfur = serial(m, base + 4);
    assertEquals("CYS", m.getAtomAmino(sulfur));
    assertEquals(base == 0 ? "A" : "B", m.getAtomChainId(sulfur));
    assertEquals(16, m.getAtomicNo(sulfur));
    assertEquals("SG", m.getAtomName(sulfur));
    assertEquals(x, m.getAtomX(sulfur));
    assertEquals(1.13, m.getAtomY(sulfur));
    assertEquals(-.08, m.getAtomZ(sulfur));
    for (int[] edge :
        new int[][] {{1, 2, 1}, {2, 3, 1}, {3, 4, 1}, {2, 5, 1}, {5, 6, 2}, {5, 7, 1}}) {
      if (edge[1] == 7 && !oxt) continue;
      int b = m.getBond(serial(m, base + edge[0]), serial(m, base + edge[1]));
      assertTrue(b >= 0);
      assertEquals(edge[2], m.getBondOrder(b));
    }
    assertEquals("O", m.getAtomName(serial(m, base + 6)));
    if (oxt) assertEquals("OXT", m.getAtomName(serial(m, base + 7)));
  }

  @Test
  void cysteineSideChain() throws Exception {
    for (boolean oxt : new boolean[] {false, true}) {
      var m = protein(cys(0, 0, true, oxt));
      assertEquals(oxt ? 7 : 6, m.getAllAtoms());
      assertEquals(oxt ? 6 : 5, m.getAllBonds());
      checkCys(m, 0, 0.0, oxt);
    }
  }

  @Test
  void disulfide() throws Exception {
    for (double gap : new double[] {2.03, 3.0, 6.0}) {
      String input = cys(0, 0, true, true) + cys(10, gap, true, true);
      var m = protein(input);
      assertEquals(14, m.getAllAtoms());
      checkCys(m, 0, 0, true);
      checkCys(m, 10, gap, true);
      int bridge = m.getBond(serial(m, 4), serial(m, 14));
      if (gap == 2.03) {
        assertEquals(13, m.getAllBonds());
        assertTrue(bridge >= 0);
        assertEquals(1, m.getBondOrder(bridge));
      } else {
        assertEquals(12, m.getAllBonds());
        assertEquals(-1, bridge);
      }
    }
  }

  private static String glyAfterCys(String chain) {
    return line(false, 11, " N  ", "", "GLY", chain, 2, "", -3.73, -3.24, -1.18, 1, "N")
        + line(false, 12, " CA ", "", "GLY", chain, 2, "", -4.40, -4.52, -1.18, 1, "C")
        + line(false, 13, " C  ", "", "GLY", chain, 2, "", -5.90, -4.39, -1.18, 1, "C")
        + line(false, 14, " O  ", "", "GLY", chain, 2, "", -6.40, -3.24, -1.18, 1, "O")
        + line(false, 15, " OXT", "", "GLY", chain, 2, "", -6.65, -5.37, -1.18, 1, "O")
        + "TER      16      GLY "
        + chain
        + "   2\n";
  }

  @Test
  void chainBreaks() throws Exception {
    for (String input :
        List.of(
            cys(0, 0, true, false) + glyAfterCys("A"),
            cys(0, 0, false, false) + glyAfterCys("B"),
            cys(0, 0, true, false) + glyAfterCys("B"))) {
      var m = protein(input);
      assertEquals(-1, m.getBond(serial(m, 5), serial(m, 11)));
      assertEquals(9, m.getAllBonds());
      checkCys(m, 0, 0, false);
    }
  }

  private static void cysteinePeptide() throws Exception {
    for (boolean tripeptide : new boolean[] {false, true}) {
      var m =
          protein((tripeptide ? precedingGly() : "") + cys(0, 0, false, false) + glyAfterCys("A"));
      assertEquals(tripeptide ? 15 : 11, m.getAllAtoms());
      if (tripeptide) assertEquals(1, m.getBondOrder(m.getBond(serial(m, 103), serial(m, 1))));
      checkCys(m, 0, 0, false);
      int link = m.getBond(serial(m, 5), serial(m, 11));
      assertEquals(-1, link);
      assertEquals(tripeptide ? 13 : 9, m.getAllBonds());
    }
  }

  // These side-chain names are independent of the template encoding. The synthetic
  // coordinates tag individual records for a mapping check, not a geometry test.
  private static final String[] RESIDUES = {
    "ALA CB",
    "ARG CB CG CD NE CZ NH1 NH2",
    "ASN CB CG OD1 ND2",
    "ASP CB CG OD1 OD2",
    "GLN CB CG CD OE1 NE2",
    "GLU CB CG CD OE1 OE2",
    "GLY",
    "HIS CB CG ND1 CD2 CE1 NE2",
    "ILE CB CG1 CG2 CD1",
    "LEU CB CG CD1 CD2",
    "LYS CB CG CD CE NZ",
    "MET CB CG SD CE",
    "PHE CB CG CD1 CD2 CE1 CE2 CZ",
    "PRO CB CG CD",
    "SER CB OG",
    "THR CB OG1 CG2",
    "TRP CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR CB CG CD1 CD2 CE1 CE2 CZ OH",
    "VAL CB CG1 CG2",
    "CYS CB SG"
  };

  private static void templateRecords(boolean oxt, boolean duplicate, boolean cysteine)
      throws Exception {
    for (String row : RESIDUES) {
      String[] fields = row.split(" ");
      String code = fields[0];
      if (!cysteine && code.equals("CYS")) continue;
      var records = new ArrayList<>(read(gly().replace("GLY", code)).getAtomRecords());
      if (!oxt) records.remove(4);
      for (int i = 1; i < fields.length; i++) {
        String name = fields[i];
        records.add(
            new AtomRecord(
                false,
                20 + i,
                name,
                "",
                7,
                code,
                "A",
                7,
                "",
                i,
                -i,
                0,
                1,
                18,
                name.substring(0, 1)));
      }
      var m = AminoAcids.createResidue(code, records);
      assertNotNull(m, code);
      m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
      assertEquals(records.size() + (duplicate && !oxt ? 1 : 0), m.getAllAtoms(), code);
      for (var r : records) {
        if (duplicate && r.getSerialId() == 5) continue;
        int matches = 0;
        for (int a = 0; a < m.getAllAtoms(); a++) {
          if (m.getAtomSequence(a) != r.getSerialId()) continue;
          matches++;
          assertEquals(r.getLabelAtomName(), m.getAtomName(a), code);
          assertEquals(r.getAtomicNo(), m.getAtomicNo(a), code);
          assertEquals(r.getX(), m.getAtomX(a));
          assertEquals(r.getY(), m.getAtomY(a));
          assertEquals(r.getZ(), m.getAtomZ(a));
        }
        assertEquals(duplicate && r.getSerialId() == 4 ? 2 : 1, matches, row);
      }
      if (!duplicate) {
        int c = serial(m, 3);
        assertEquals(2, m.getBondOrder(m.getBond(c, serial(m, 4))), code);
        if (oxt) assertEquals(1, m.getBondOrder(m.getBond(c, serial(m, 5))), code);
      }
      if (!oxt) {
        var next = AminoAcids.createResidue("GLY", read(nextGly()).getAtomRecords());
        next.ensureHelperArrays(Molecule3D.cHelperNeighbours);
        var chain = new ProteinSynthesizer();
        assertTrue(chain.addResidue(m), code);
        assertTrue(chain.addResidue(next), code);
        var pair = chain.getProtein();
        assertEquals(records.size() + 5, pair.getAllAtoms(), code);
        assertEquals(1, pair.getBondOrder(pair.getBond(serial(pair, 3), serial(pair, 5))), code);
        assertEquals(2, pair.getBondOrder(pair.getBond(serial(pair, 3), serial(pair, 4))), code);
      }
    }
  }

  private static void glycineBreaks(boolean original) throws Exception {
    String next = nextGly().replace("TER      10", "TER      20");
    for (int id = 5; id <= 9; id++) next = next.replace("ATOM      " + id, "ATOM     1" + id);
    for (boolean oxt : new boolean[] {false, true}) {
      String first = gly().substring(0, gly().indexOf(oxt ? "TER" : "ATOM      5"));
      for (boolean ter : new boolean[] {false, true}) {
        String ending = ter ? "TER       6      GLY A   7\n" : "";
        // Keep the C–N distance of the positive peptide control even across chains.
        var m = protein(first + ending + next.replace("GLY A", "GLY B"));
        int link = m.getBond(serial(m, 3), serial(m, 15));
        assertEquals(original && !ter, link >= 0);
        assertEquals(original ? (ter ? 10 : 9) : (oxt ? 10 : 9), m.getAllAtoms());
        assertEquals(original || oxt ? 8 : 7, m.getAllBonds());
        if (ter) {
          var same = protein(first + ending + next);
          assertEquals(-1, same.getBond(serial(same, 3), serial(same, 15)));
        }
      }
    }
  }

  @Test
  void noOxtCompatibility() throws Exception {
    // pdb-005. An absent terminal OXT should not cause O to be copied twice.
    String input =
        gly().substring(0, gly().indexOf("ATOM      5")) + "TER       5      GLY A   7\n";
    var records = read(input).getAtomRecords();
    assertEquals(4, records.size());
    assertTrue(records.get(3).isTerminalC());
    for (var m : List.of(AminoAcids.createResidue("GLY", records), protein(input))) {
      assertEquals(5, m.getAllAtoms());
      assertEquals(4, m.getAllBonds());
      int copies = 0;
      for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomSequence(i) == 4) copies++;
      assertEquals(2, copies);
    }
    templateRecords(false, true, false);
    glycineBreaks(true);
  }

  @Test
  void ligandInput() throws Exception {
    var e = read(ligand(false) + bonds());
    assertEquals(2, e.getAtomRecords().size());
    assertTrue(e.getAtomRecords().stream().allMatch(AtomRecord::isHetAtom));
    assertEquals("MOH", e.getAtomRecords().get(0).getResName());
    methanol(read(gly() + ligand(false) + bonds()).extractMols().get(LIGAND_GROUP).get(0));
  }

  @Test
  void ligandOnly() throws Exception {
    // pdb-004. Already parsed ligand records should not require an unrelated protein.
    for (boolean water : new boolean[] {false, true}) {
      String input = ligand(false) + (water ? solvent() : "") + bonds();
      var e = read(input);
      assertThrows(NoSuchElementException.class, () -> e.extractMols());
      assertThrows(NoSuchElementException.class, () -> e.extractMols(true, false));
    }
    var waterOnly = read(solvent());
    assertThrows(NoSuchElementException.class, () -> waterOnly.extractMols());
  }

  private static String precedingGly() {
    return line(false, 101, " N  ", "", "GLY", "A", 0, "", -2.58, -6.69, 2.71, 1, "N")
        + line(false, 102, " CA ", "", "GLY", "A", 0, "", -2.58, -5.24, 2.48, 1, "C")
        + line(false, 103, " C  ", "", "GLY", "A", 0, "", -2.58, -4.55, 1.14, 1, "C")
        + line(false, 104, " O  ", "", "GLY", "A", 0, "", -2.58, -5.00, 0.02, 1, "O");
  }

  @Test
  void glycineToCysteine() throws Exception {
    var m = protein(precedingGly() + cys(0, 0, true, true));
    assertEquals(11, m.getAllAtoms());
    assertEquals(10, m.getAllBonds());
    checkCys(m, 0, 0, true);
    assertEquals(1, m.getBondOrder(m.getBond(serial(m, 103), serial(m, 1))));
    assertEquals(2, m.getBondOrder(m.getBond(serial(m, 103), serial(m, 104))));
  }

  @Test
  void sideChainOxygen() throws Exception {
    String backbone = gly().substring(0, gly().indexOf("TER")).replace("GLY", "SER");
    var m =
        protein(
            backbone
                + line(false, 6, " CB ", "", "SER", "A", 7, "", 1.9, -.7, 2.28, 1, "C")
                + line(false, 7, " OG ", "", "SER", "A", 7, "", 3.3, -.6, 2.58, 1, "O")
                + "TER       8      SER A   7\n");
    int oxygen = serial(m, 7);
    assertEquals("OG", m.getAtomName(oxygen));
    assertEquals(8, m.getAtomicNo(oxygen));
    assertEquals(3.3, m.getAtomX(oxygen));
    assertEquals(.6, m.getAtomY(oxygen));
    assertEquals(-2.58, m.getAtomZ(oxygen));
    assertEquals(1, m.getBondOrder(m.getBond(serial(m, 6), oxygen)));
    assertEquals(7, m.getAllAtoms());
    assertEquals(6, m.getAllBonds());
  }
}
