import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.chem.mmp.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmpLookupTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  private static String group(String smiles) {
    var m = mol(smiles);
    int r = m.addAtom(142);
    m.setAtomCustomLabel(r, "#");
    m.addBond(0, r, Molecule.cBondTypeSingle);
    return new Canonizer(m, Canonizer.ENCODE_ATOM_CUSTOM_LABELS).getIDCode();
  }

  private static final String KEY = group("CCCC"), FROM = group("O"), TO = group("Cl");
  private static final String ALCOHOL = mol("CCCCO").getIDCode(),
      CHLORIDE = mol("CCCCCl").getIDCode();

  private static String export() throws Exception {
    var sdf = new StringBuilder();
    int n = 0;
    for (String s : List.of("CCCCO", "CCCCCl")) {
      var m = mol(s);
      m.setName("M" + (++n));
      sdf.append(new MolfileCreator(m).getMolfile())
          .append(">  <A>\n")
          .append(n)
          .append("\n\n$$$$\n");
    }
    var parser = new SDFileParser(new StringReader(sdf.toString()), new String[] {"A"});
    var text = new StringWriter();
    new MMP("tiny", parser, false).writeMMPFile(new PrintWriter(text));
    return text.toString();
  }

  private static MMPReader read(String data) throws Exception {
    return new MMPReader(new BufferedReader(new StringReader(data)), false);
  }

  private static List<String[]> rows(String data) {
    return data.lines()
        .filter(s -> !s.isEmpty() && !s.startsWith("<"))
        .map(s -> s.split("\t", -1))
        .toList();
  }

  private static String[] pair(MMPReader r, String id, String key) {
    String text = r.getMMPsDWAR(id, new String[] {key}, FROM, TO, 0, List.of("A"));
    return rows(text).stream()
        .filter(row -> row.length > 5 && "M1".equals(row[5]))
        .findFirst()
        .orElseThrow();
  }

  @Test
  void measuredPair() throws Exception {
    String data = export();
    // Each terminal C-O, C-Cl or C-C cut retains four heavy atoms on the key side.
    for (String line :
        List.of(
            "<moleculesrowcount=2>",
            "<mmpuniquefragmentsrowcount=7>",
            "<mmpfragmentsrowcount=4>",
            "<mmprowcount=2>")) assertTrue(data.contains(line));
    var reader = read(data);
    var keys = new String[] {KEY};
    assertEquals(2, reader.getChemicalSpaceSize(KEY));
    assertEquals(2, reader.getChemicalSpaceSize(keys));
    assertEquals(1, reader.getChemicalSpaceSize(group("CCCO")));
    assertEquals(0, reader.getChemicalSpaceSize(group("CCCOC")));
    var values = new HashSet<String>();
    for (String line : reader.getChemicalSpace(keys, FROM, "A")) {
      String[] columns = line.split("\t", -1);
      values.add(columns[0] + " " + columns[2] + " " + columns[3]);
    }
    assertEquals(Set.of(ALCOHOL + " M1 1", CHLORIDE + " M2 2"), values);
    var space = rows(reader.getChemicalSpaceDWAR(ALCOHOL, keys, "A"));
    assertEquals(3, space.size());
    assertEquals(Set.of(ALCOHOL, CHLORIDE), Set.of(space.get(1)[0], space.get(2)[0]));
    assertEquals(1, reader.getTransformationsSize(FROM, 0, 0));
    assertEquals(0, reader.getTransformationsSize(FROM, 1, 2));
    assertEquals(1, reader.getTransformationsSize(TO, 0, 0));
    assertArrayEquals(
        new String[] {FROM, TO, "1", "1"},
        reader.transformationsListToTable(keys, FROM, 0, 0).get(0));
    assertArrayEquals(
        new String[] {TO, FROM, "1", "1"},
        reader.transformationsListToTable(keys, TO, 0, 0).get(0));
    var comparison = pair(reader, ALCOHOL, KEY);
    assertEquals(ALCOHOL, comparison[1]);
    assertEquals(CHLORIDE, comparison[3]);
    assertArrayEquals(
        new String[] {"M1", "M2", "6", "1", "2", "1"}, Arrays.copyOfRange(comparison, 5, 11));
    var summary =
        rows(reader.getTransformationsDWAR(ALCOHOL, keys, FROM, 0, 0, 0, List.of("A"))).get(1);
    assertEquals(CHLORIDE, summary[3]);
    assertEquals("0", summary[2]);
    // The name at index 5 is tracked separately in mmp-006.
    assertArrayEquals(new String[] {"true", "1", "1", "", "1"}, Arrays.copyOfRange(summary, 6, 11));
    String json =
        reader.getTransformationsJSON(ALCOHOL, keys, FROM, 0, 0, MMPReader.SORT_BY_SIMILARITY);
    assertTrue(json.contains("\"similarities\": [6]"));
    assertTrue(json.contains("\"current\": true"));
  }

  private static void unseenKey(String key, int expected) throws Exception {
    var r = read(export());
    String id = mol("O" + key).getIDCode(), fragment = group(key);
    assertNull(r.fragmentToFragmentIndex(fragment));
    String first = pair(r, id, fragment)[7];
    String second = pair(r, id, fragment)[7];
    assertEquals(String.valueOf(expected), second);
    assertEquals(PIN ? "0" : second, first);
    assertEquals(0, r.getChemicalSpaceSize(fragment));
    assertEquals("6", pair(r, ALCOHOL, KEY)[7]);
  }

  private static void firstLookup() {
    var table = new MMPUniqueFragments();
    String key = group("CCOCC");
    var first = table.fragmentIDToFragment(new String[] {key});
    assertEquals(1, table.getUniqueFragmentsCount());
    var second = table.fragmentIDToFragment(key);
    assertEquals(5, second.getFragmentAtoms());
    assertEquals(0, second.getFragmentIndex());
    assertEquals(5, second.getFragmentFP().length);
    if (PIN) assertNull(first);
    else assertSame(second, first);
  }

  @Test
  void newEnvironment() {
    assertAll(
        MmpLookupTest::firstLookup,
        () -> unseenKey("CCOCC", 2),
        () -> unseenKey("COCCC", 1),
        () -> unseenKey("c1ccccc1", 0));
  }
}
