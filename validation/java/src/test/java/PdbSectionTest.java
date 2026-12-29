import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.io.pdb.mmcif.*;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbSectionTest {
  private static String row(String text) {
    assertTrue(text.length() <= 80);
    return text + " ".repeat(80 - text.length());
  }

  private static List<String> rows() {
    return List.of(
        row("REMARK   2 RESOLUTION.    1.90 ANGSTROMS."),
        row("HETNAM     ATP ADENOSINE-5'-"),
        row("HETNAM   2 ATP TRIPHOSPHATE"),
        row("HETNAM      NI NICKEL (II) ION"),
        row("HETSYN     ATP ADENOSINE TRIPHOSPHATE;"),
        row("HETSYN   2 ATP ATP"),
        row("HETSYN      NI NICKEL ION"),
        row("FORMUL   2  ATP    C10 H16 N5"),
        row("FORMUL   2  ATP  2 O13 P3"),
        row("FORMUL   3   NI    NI 2+"),
        row("FORMUL   4  HOH   *12(H2 O)"),
        row("SITE     1 AC1  5 GLY X  -1  SER X   1  HIS X   2A ASP X  12"),
        row("SITE     2 AC1  5 HOH X 103"),
        row("SITE     1 AC2  1 GLY Y  35"),
        row("HETATM    1 NI    NI A   1       0.000   0.000   0.000  1.00 15.00          NI"),
        row("END"));
  }

  @Test
  void metadataSections() throws Exception {
    var raw = rows();
    var name = new HetNameParser();
    var syn = new HetSynonymParser();
    var formula = new FormulaParser();
    var site = new SiteParser();
    SectionAccess.read(name, raw, 1);
    assertEquals(4, name.getIndexLine());
    SectionAccess.read(syn, raw, name.getIndexLine());
    assertEquals(7, syn.getIndexLine());
    SectionAccess.read(formula, raw, syn.getIndexLine());
    assertEquals(11, formula.getIndexLine());
    SectionAccess.read(site, raw, formula.getIndexLine());
    assertEquals(14, site.getIndexLine());
    var expectedNames = Map.of("ATP", "ADENOSINE-5'- TRIPHOSPHATE", " NI", "NICKEL (II) ION");
    var expectedSyn = Map.of("ATP", "ADENOSINE TRIPHOSPHATE; ATP", " NI", "NICKEL ION");
    var expectedFormula = Map.of("ATP", "C10 H16 N5 O13 P3", " NI", "NI 2+", "HOH", "12(H2 O)");
    var expectedSite =
        Map.of("AC1", "GLY X  -1  SER X   1  HIS X   2A ASP X  12 HOH X 103", "AC2", "GLY Y  35");
    assertEquals(expectedNames, name.getHMId_Name());
    assertEquals(expectedSyn, syn.getHMId_Synonyms());
    assertEquals(expectedFormula, formula.getHMId_Formula());
    assertEquals(expectedSite, site.getHMId_Site());
    try (var reader = new BufferedReader(new StringReader(String.join("\n", raw) + "\n"))) {
      var entry = new PDBFileParser().parse(reader);
      expectedNames.forEach((id, text) -> assertEquals(text, entry.getName(id)));
      expectedSyn.forEach((id, text) -> assertEquals(text, entry.getSynonyms(id)));
      expectedFormula.forEach((id, text) -> assertEquals(text, entry.getFormula(id)));
      expectedSite.forEach((id, text) -> assertEquals(text, entry.getSite(id)));
      assertEquals("1.90", entry.getResolution());
      assertEquals(1, entry.getAtomRecords().size());
      assertEquals("NI", entry.getAtomRecords().get(0).getResName());
      assertEquals(28, entry.getAtomRecords().get(0).getAtomicNo());
    }
    var old = name.getHMId_Name();
    SectionAccess.read(name, raw.subList(3, 4), 0);
    assertEquals(1, name.getIndexLine());
    assertEquals(Map.of(" NI", "NICKEL (II) ION"), name.getHMId_Name());
    assertEquals(expectedNames, old);
    assertThrows(RuntimeException.class, () -> SectionAccess.read(new SiteParser(), raw, 7));
  }

  @Test
  void isolatedRemarks() throws Exception {
    var lines =
        List.of(
            row("TITLE     EXAMPLE"),
            row("REMARK   1 REFERENCE 1"),
            row("REMARK   2 RESOLUTION.    1.90 ANGSTROMS."),
            row("REMARK   3 REFINEMENT."),
            row("REMARK   3   PROGRAM     EXAMPLE"),
            row("REMARK 800 SITE"),
            row("REMARK 800 SITE_IDENTIFIER: AC1"),
            row("SEQRES   1 X    1  GLY"));
    var p = new RemarkParser();
    SectionAccess.read(p, lines, 1);
    assertEquals(7, p.getIndexLine());
    assertEquals(
        Map.of(
            1,
            " REFERENCE 1",
            2,
            " RESOLUTION. 1.90 ANGSTROMS.",
            3,
            " REFINEMENT. PROGRAM EXAMPLE",
            800,
            " SITE SITE_IDENTIFIER: AC1"),
        p.getHmNo_Remark());
    SectionAccess.read(p, lines, 7);
    assertEquals(7, p.getIndexLine());
    assertTrue(p.getHmNo_Remark().isEmpty());
  }

  private static class Tokens extends MMCIFElement {
    String take() throws IOException {
      return nextValue();
    }
  }

  @Test
  void mmcifReset() throws Exception {
    var tokens = new Tokens();
    try (var reader = new BufferedReader(new StringReader("'Value one'\n#\n_entry.id NEXT\n#\n"))) {
      tokens.init("_struct.title", reader);
      assertFalse(tokens.isDone());
      assertEquals("_struct.title", tokens.take());
      assertEquals("Value one", tokens.take());
      assertNull(tokens.take());
      assertTrue(tokens.isDone());
      tokens.init(reader.readLine(), reader);
      assertFalse(tokens.isDone());
      assertEquals("_entry.id", tokens.take());
      assertEquals("NEXT", tokens.take());
      assertNull(tokens.take());
      assertTrue(tokens.isDone());
    }
  }
}
