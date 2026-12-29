import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.DWARFileParser;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openmolecules.chem.conf.gen.*;

class DiagnosticTableTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  static ConformerGenerator sample(int n) {
    var g = new ConformerGenerator(123L, null, false);
    g.setDiagnosticMode(true);
    g.setTimeOut(0);
    g.setUseSelfOrganizerIfAllFails(false);
    assertTrue(g.initializeConformers(new SmilesParser().parseMolecule("C".repeat(n)), 1, 400, false));
    while (g.getNextConformer() != null) assertTrue(g.getConformerCount() <= 27);
    assertEquals(n - 3, g.getRotatableBondCount());
    assertEquals((int) Math.pow(3, n - 3), g.getDiagnostics().getDiagnostics().size());
    return g;
  }

  static String body(Path path) throws Exception {
    String file = Files.readString(path).replace("\r\n", "\n");
    return file.substring(file.indexOf("</column properties>\n") + "</column properties>\n".length(),
        file.indexOf("<datawarrior properties>"));
  }

  @Test
  void numericColumns() throws Exception {
    var g = sample(6);
    var d = g.getDiagnostics();
    var e = dir.resolve("rules.dwar");
    d.writeEliminationRuleFile(e.toString());
    StringBuilder expected = new StringBuilder("Structure\tcoords\tconformer\telim_rules\n");
    int index = 0;
    for (var row : d.getDiagnostics()) {
      expected.append(row.getIDCode()).append('\t').append(row.getCoords()).append('\t');
      if (PIN) expected.append((char) index);
      else expected.append(index);
      expected.append('\t');
      for (var rule : row.getEliminationRules()) expected.append(rule).append("<NL>");
      expected.append('\n');
      index++;
    }
    assertEquals(expected.toString(), body(e));
    if (!PIN) {
      // These diagnostic tables omit the optional file wrapper required by this reader.
      String header = "<datawarrior-fileinfo>\n</datawarrior-fileinfo>\n";
      var parser = new DWARFileParser(new java.io.StringReader(header + Files.readString(e)));
      int n = 0;
      while (parser.next())
        assertEquals(Integer.toString(n++), parser.getFieldData(parser.getFieldIndex("conformer")));
      parser.close();
      assertEquals(27, n);
    }
    var b = dir.resolve("bonds.dwar");
    d.writeRotatableBondsFile(b.toString());
    String[] lines = body(b).split("\n");
    assertEquals(4, lines.length);
    assertEquals(6, lines[0].split("\t").length);
    for (int i = 0; i < 3; i++) {
      var rb = g.getRotatableBonds()[i];
      var values = new StringJoiner("<NL>");
      for (int f : rb.getDefaultFrequencies())
        values.add(PIN ? Character.toString((char) f) : Integer.toString(f));
      String[] columns = lines[i+1].split("\t", -1);
      assertEquals(PIN ? 8 : 6, columns.length);
      assertEquals(rb.getTorsionID(), columns[1]);
      assertEquals("68<NL>180<NL>292", columns[3]);
      assertEquals(values.toString(), String.join("\t", Arrays.copyOfRange(columns, 4, columns.length-1)));
    }
    var r = dir.resolve("fragments.dwar");
    d.writeRigidFragmentFile(r.toString());
    lines = body(r).split("\n");
    assertEquals(5, lines.length);
    assertEquals(7, lines[0].split("\t").length);
    for (int i = 0; i < 4; i++) {
      var columns = lines[i+1].split("\t", -1);
      assertEquals(PIN ? 8 : 7, columns.length);
      assertEquals(Integer.toString(i), columns[2]);
      assertEquals("0", columns[3]);
      assertEquals("1", columns[4]);
      assertEquals(g.getRigidFragments()[i].getConformer(0).getSize(), columns[6].split("<NL>").length);
    }
  }

  @Test
  void attempts() throws Exception {
    for (int n = 4; n <= 6; n++) {
      var g = sample(n);
      var d = g.getDiagnostics();
      var all = dir.resolve(n+"all.dwar");
      var space = dir.resolve(n+"space.dwar");
      d.writeAllConformersFile(all.toString());
      d.writePermutationSpace(space.toString());
      String[] rows = body(all).split("\n");
      assertEquals(d.getDiagnostics().size()+1, rows.length);
      int i = 0;
      for (var entry : d.getDiagnostics()) {
        var fields = rows[++i].split("\t", -1);
        assertEquals(2*n+2, fields.length);
        assertEquals(entry.getIDCode(), fields[0]);
        assertEquals(entry.getCoords(), fields[1]);
        assertEquals(entry.getName(), fields[2]);
        assertEquals(entry.isSuccess() ? "yes" : "no", fields[3]);
      }
      var data = Files.readAllLines(space);
      assertEquals(n, data.get(0).split("\t").length);
      var columns = data.get(1).split("\t");
      assertEquals(n, columns.length);
      assertEquals(Integer.toString(rows.length-1), columns[n-1]);
      assertEquals(n-2, columns[0].trim().split(" ").length);
    }
  }
}
