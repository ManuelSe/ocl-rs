import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.io.RDFileParser;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.io.RXNFileV3Creator;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ReactionFileTest {
  @TempDir Path dir;

  private static String input(int version) throws IOException {
    return Files.readString(Path.of("../rxn/substitution" + (version == 3 ? ".v3" : "") + ".rxn"));
  }

  // Compare by map number only. The V3000 fixture reverses both orders on each side.
  private static void substitution(Reaction r) {
    assertNotNull(r);
    assertEquals(2, r.getReactants());
    assertEquals(2, r.getProducts());
    for (boolean product : new boolean[] {false, true}) {
      Set<Integer> seen = new HashSet<>();
      int h = 0, charge = 0, bonds = 0;
      for (int n = 0; n < 2; n++) {
        var m = product ? r.getProduct(n) : r.getReactant(n);
        m.ensureHelperArrays(Molecule.cHelperNeighbours);
        assertTrue(m.getAllAtoms() == 1 || m.getAllAtoms() == 2);
        assertEquals(m.getAllAtoms() - 1, m.getAllBonds());
        for (int a = 0; a < m.getAllAtoms(); a++) {
          int map = m.getAtomMapNo(a);
          assertTrue(seen.add(map));
          int z = switch (map) {
            case 3 -> 17;
            case 7 -> 6;
            case 9 -> 8;
            default -> throw new AssertionError("Unexpected map " + map);
          };
          assertEquals(z, m.getAtomicNo(a));
          assertEquals(map == 7 ? 13 : 0, m.getAtomMass(a));
          assertEquals(map == (product ? 3 : 9) ? -1 : 0, m.getAtomCharge(a));
          assertEquals(map == 7 ? 3 : map == 9 ? 1 : 0, m.getImplicitHydrogens(a));
          charge += m.getAtomCharge(a);
          h += m.getImplicitHydrogens(a);
        }
        if (m.getAllBonds() == 1) {
          assertEquals(1, m.getBondOrder(0));
          assertEquals(Set.of(7, product ? 9 : 3),
              Set.of(m.getAtomMapNo(m.getBondAtom(0, 0)), m.getAtomMapNo(m.getBondAtom(1, 0))));
          bonds++;
        }
      }
      assertEquals(Set.of(3, 7, 9), seen);
      assertEquals(1, bonds);
      assertEquals(4, h);
      assertEquals(-1, charge);
    }
  }

  @Test
  void independentFilesAndBom() throws Exception {
    var p = new RXNFileParser();
    for (int v : new int[] {2, 3}) {
      String s = input(v);
      Reaction r = new Reaction();
      assertTrue(p.parse(r, new BufferedReader(new StringReader(s)), true));
      assertEquals("substitution", r.getName());
      substitution(r);
      Path file = dir.resolve("v" + v + ".rxn");
      Files.writeString(file, "\ufeff" + s.replace("\n", "\r\n"));
      substitution(p.getReaction(file.toFile(), true));
    }
  }

  private static String write(Reaction r, int version) throws IOException {
    var buffer = new StringWriter();
    if (version == 2) {
      var writer = new RXNFileCreator(r, "v2");
      writer.writeRXNfile(buffer);
      assertEquals(writer.getRXNfile(), buffer.toString());
    } else {
      var writer = new RXNFileV3Creator(r, "v3");
      writer.writeRXNfile(buffer);
      assertEquals(writer.getRXNfile(), buffer.toString());
    }
    var lines = buffer.toString().lines().toList();
    assertEquals(version == 2 ? "$RXN" : "$RXN V3000", lines.get(0));
    assertTrue(lines.get(3).startsWith("OCL_RXN_V1.0:"));
    assertEquals(version == 2 ? "  2  2" : "M  V30 COUNTS 2 2", lines.get(4));
    return buffer.toString();
  }

  @Test
  void connectionTablesAndEmbeddedCode() throws Exception {
    var p = new RXNFileParser();
    for (int from : new int[] {2, 3}) {
      var r = p.getReaction(input(from));
      for (int to : new int[] {2, 3}) {
        String text = write(r, to);
        substitution(r);
        substitution(p.getReaction(text));
        substitution(p.getReaction(text, true));
        String headerOnly = text.substring(0, text.indexOf(text.lines().toList().get(4)));
        substitution(p.getReaction(headerOnly));
      }
    }
  }

  @Test
  void semanticControlsAndParserRecovery() throws Exception {
    var p = new RXNFileParser();
    var wrongMap = p.getReaction(input(3).replace("O 8.5 0 0 9", "O 8.5 0 0 8"));
    assertThrows(AssertionError.class, () -> substitution(wrongMap));
    var wrongCharge = p.getReaction(input(2).replace("M  CHG  1   1  -1", "M  CHG  1   1   1"));
    assertThrows(AssertionError.class, () -> substitution(wrongCharge));
    for (String bad : List.of("", "$MOL", input(2).replace("$MOL", "bad"),
            input(2).substring(0, input(2).lastIndexOf("M  END")))) {
      var ex = assertThrows(Exception.class, () -> p.parse(new Reaction(), bad));
      assertTrue(ex.getMessage().contains("not found"));
    }
    assertThrows(NumberFormatException.class,
        () -> p.parse(new Reaction(), input(3).replace("COUNTS 2 2", "COUNTS x 2")));
    assertFalse(p.parse(new Reaction(), input(3).replace("COUNTS", "OTHER")));
    substitution(p.getReaction(input(3)));
  }

  @Test
  void missingProductBlock() throws Exception {
    var p = new RXNFileParser();
    String complete = input(3);
    String cut = complete.substring(0, complete.indexOf("M  V30 BEGIN PRODUCT"));
    // rxn-001. An unexpected rejection requires review on a new pin.
    String countsOnly = complete.substring(0, complete.indexOf("M  V30 BEGIN REACTANT"));
    for (boolean ignoreIdCode : new boolean[] {false, true}) {
      var partial = new Reaction();
      assertTrue(p.parse(partial, cut, ignoreIdCode));
      assertEquals(2, partial.getReactants());
      assertEquals(0, partial.getProducts());
      assertThrows(AssertionError.class, () -> substitution(partial));
      var empty = new Reaction();
      assertTrue(p.parse(empty, countsOnly, ignoreIdCode));
      assertEquals(0, empty.getMolecules());
      assertThrows(AssertionError.class, () -> substitution(empty));
      substitution(p.getReaction(complete, ignoreIdCode));
    }
  }

  private static RDFileParser rd(String records) {
    return new RDFileParser(new StringReader("$RDFILE 1\n$DATM 12/19/26 00:00\n" + records));
  }

  @Test
  void rdFieldsStayWithTheirRecord() throws Exception {
    String records = "$RFMT\n" + input(2) + "$DTYPE label\n$DATUM β\n$DTYPE batch\n$DATUM 10\n"
        + "$RFMT\n" + input(3) + "$DTYPE batch\n$DATUM 11\n";
    var schema = rd(records);
    assertEquals(Set.of("label", "batch"), Set.of(schema.getFieldNames()));
    assertEquals(2, schema.getRowCount());
    assertFalse(schema.hasNext());
    var reader = rd(records);
    for (int i = 0; i < 2; i++) {
      assertTrue(reader.hasNext());
      assertTrue(reader.isReactionNext());
      assertFalse(reader.isMoleculeNext());
      substitution(reader.getNextReaction());
      assertEquals(i == 0 ? "β" : null, reader.getFieldData("label"));
      assertEquals(Integer.toString(10 + i), reader.getFieldData("batch"));
      assertEquals(2 - i, reader.getFieldData().size());
    }
    assertFalse(reader.hasNext());
    assertNull(reader.getNextReaction());
    assertNull(rd("$RFMT\nbad\n").getNextReaction());
    assertFalse(new RDFileParser(new StringReader("$RDFILE 0\n")).hasNext());
  }
}
