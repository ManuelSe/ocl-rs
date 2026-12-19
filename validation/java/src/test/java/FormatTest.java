import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FormatTest {
  private static final Path DIR = Path.of("../formats");

  record Case(String[] inputs, double[][] atoms, int[][] edges) {}

  private static StereoMolecule parse(String text) {
    var m = new StereoMolecule();
    assertTrue(new MolfileParser().parse(m, text));
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String write(StereoMolecule m, int version) {
    String text =
        version == 2
            ? new MolfileCreator(m, false).getMolfile()
            : new MolfileV3Creator(m, false).getMolfile();
    assertTrue(text.lines().skip(3).findFirst().orElseThrow().endsWith("V" + version + "000"));
    return text;
  }

  private static void check(Case c, StereoMolecule m) {
    assertEquals("isotope salt", m.getName());
    assertEquals(4, c.atoms.length);
    assertEquals(2, c.edges.length);
    assertEquals(c.atoms.length, m.getAllAtoms());
    assertEquals(c.edges.length, m.getAllBonds());
    for (int i = 0; i < c.atoms.length; i++) {
      assertArrayEquals(
          c.atoms[i],
          new double[] {
            m.getAtomicNo(i),
            m.getAtomMass(i),
            m.getAtomCharge(i),
            m.getAtomMapNo(i),
            m.getAtomX(i),
            m.getAtomY(i),
            m.getAtomZ(i),
            m.getImplicitHydrogens(i)
          },
          0.0,
          "atom " + i);
    }
    for (int[] edge : c.edges) {
      int b = m.getBond(edge[0], edge[1]);
      assertTrue(b >= 0);
      assertEquals(edge[2], m.getBondOrder(b));
    }
  }

  @Test
  void handDrawnSalt() throws IOException {
    Case c = new Gson().fromJson(Files.readString(DIR.resolve("formate.json")), Case.class);
    assertArrayEquals(new String[] {"formate.mol", "formate.v3.mol"}, c.inputs);
    Set<String> ids = new HashSet<>();
    for (String file : c.inputs) {
      String input = Files.readString(DIR.resolve(file));
      for (String eol : new String[] {"\n", "\r\n"}) {
        var m = parse(input.replace("\n", eol));
        check(c, m);
        ids.add(m.getIDCode());
        for (int version : new int[] {2, 3}) {
          var decoded = parse(write(m, version));
          check(c, decoded);
          ids.add(decoded.getIDCode());
        }
      }
      var changed = parse(input.replace("MASS=13", "MASS=14").replace("   1  13", "   1  14"));
      assertEquals(14, changed.getAtomMass(0));
      assertFalse(ids.contains(changed.getIDCode()));
      assertThrows(AssertionError.class, () -> check(c, changed));
    }
    assertEquals(1, ids.size());
  }

  @Test
  void stereoPairs() {
    for (int version : new int[] {2, 3}) {
      for (String[] pair :
          new String[][] {
            {"I[C@](Br)(Cl)F", "I[C@@](Br)(Cl)F"},
            {"F/C=C/Cl", "F/C=C\\Cl"},
            {"OC(Cl)=[C@]=C(C)F", "OC(Cl)=[C@@]=C(C)F"}
          }) {
        Set<String> ids = new HashSet<>();
        for (String s : pair) {
          var m = Runner.parse(s);
          m.ensureHelperArrays(cHelperCIP);
          var d = parse(write(m, version));
          assertEquals(m.getIDCode(), d.getIDCode(), s);
          ids.add(d.getIDCode());
          if (s.startsWith("I"))
            assertEquals(
                s.contains("@@") ? cAtomCIPParityRorM : cAtomCIPParitySorP, d.getAtomCIPParity(1));
          if (s.startsWith("F"))
            assertEquals(
                s.contains("\\") ? cBondCIPParityZorM : cBondCIPParityEorP,
                d.getBondCIPParity(d.getBond(1, 2)));
          if (s.startsWith("O")) assertTrue(d.isCentralAlleneAtom(3));
        }
        assertEquals(2, ids.size());
      }
    }
  }

  @Test
  void enhancedStereoCollections() {
    Set<String> ids = new HashSet<>();
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int group : new int[] {0, 1}) {
        var m = Runner.parse("C[C@H](Cl)[C@H](F)Br");
        m.ensureHelperArrays(cHelperCIP);
        m.setAtomESR(1, type, 0);
        m.setAtomESR(3, type, group);
        m.ensureHelperArrays(cHelperCIP);
        String text = write(m, 3);
        String label = type == cESRTypeAnd ? "STERAC" : "STEREL";
        assertEquals(group + 1, text.lines().filter(l -> l.contains("MDLV30/" + label)).count());
        var d = parse(text);
        assertEquals(m.getIDCode(), d.getIDCode());
        assertEquals(type, d.getAtomESRType(1));
        assertEquals(type, d.getAtomESRType(3));
        assertEquals(group == 0, d.getAtomESRGroup(1) == d.getAtomESRGroup(3));
        ids.add(d.getIDCode());
      }
    assertEquals(4, ids.size());
  }

  @Test
  void mixedRecords() throws IOException {
    String first = Files.readString(DIR.resolve("formate.mol"));
    String next = write(Runner.parse("F/C=C/Cl"), 3);
    String data =
        first
            + ">  <key>\n001\n\n>  <notes>\nα\nβ\n\n$$$$\n"
            + next
            + ">  <key>\n002\n\n$$$$\n"
            + first;
    var reader = new SDFileParser(new StringReader(data), new String[] {"notes", "key"});
    assertTrue(reader.next());
    assertEquals("001", reader.getFieldData(1));
    assertEquals("α\nβ", reader.getFieldData(0));
    var m = reader.getMolecule();
    assertEquals(parse(first).getIDCode(), m.getIDCode());
    assertTrue(reader.next());
    assertEquals("002", reader.getFieldData(1));
    assertNull(reader.getFieldData(0));
    assertEquals(Runner.parse("F/C=C/Cl").getIDCode(), reader.getMolecule().getIDCode());
    assertFalse(reader.next());
    assertEquals(13, m.getAtomMass(0));
  }

  @Test
  void headerFailuresClearReusedTarget() throws IOException {
    String input = Files.readString(DIR.resolve("formate.mol"));
    var parser = new MolfileParser();
    for (String invalid :
        new String[] {
          "",
          "name\n",
          "name\nprogram\n",
          "name\nprogram\ncomment\n",
          "name\nprogram\ncomment\nbad\n"
        }) {
      var m = parse(input);
      assertFalse(parser.parse(m, invalid));
      assertEquals(0, m.getAllAtoms());
      assertEquals(0, m.getAllBonds());
      assertTrue(parser.parse(m, input));
      assertEquals(4, m.getAllAtoms());
    }
  }

  @Test
  void secondSphereTieBreak() {
    // All ligands start with carbon. Next layer sorts Br,H,H > Cl,H,H > F,H,H > H,H,H.
    for (int version : new int[] {2, 3}) {
      Set<String> ids = new HashSet<>();
      for (String marker : new String[] {"@", "@@"}) {
        var m = Runner.parse("BrC[C" + marker + "](CCl)(CF)C");
        int expected = marker.equals("@") ? cAtomCIPParitySorP : cAtomCIPParityRorM;
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(expected, m.getAtomCIPParity(2));
        var d = parse(write(m, version));
        assertEquals(expected, d.getAtomCIPParity(2));
        assertEquals(m.getIDCode(), d.getIDCode());
        ids.add(d.getIDCode());
      }
      assertEquals(2, ids.size());
    }
  }

  @Test
  void threeDimensionalSignConvention() throws IOException {
    String input = Files.readString(DIR.resolve("formate.v3.mol"));
    var m = parse(input.replace("Na -3 1 0 5", "Na -3 1 -1.25 5"));
    assertEquals(1.25, m.getAtomZ(3));
    assertEquals(parse(input).getIDCode(), m.getIDCode());
    for (int version : new int[] {2, 3}) {
      var d = parse(write(m, version));
      assertEquals(1.25, d.getAtomZ(3));
      assertEquals(-1, d.getAtomY(3));
      assertEquals(-3, d.getAtomX(3));
    }
  }
}
