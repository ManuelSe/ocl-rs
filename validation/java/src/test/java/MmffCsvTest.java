import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.table.Angle;
import com.actelion.research.chem.forcefield.mmff.table.Atom;
import com.actelion.research.chem.forcefield.mmff.table.Torsion;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmffCsvTest {
  private static final String RES = "/resources/forcefield/mmff94/";
  private static final Path ROOT =
      Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94");
  private static final String[] FILES = {
    "angle",
    "atom",
    "bci",
    "bndk",
    "bond",
    "covrad",
    "def",
    "dfsb",
    "herschbachlaurie",
    "outofplane",
    "pbci",
    "stbn",
    "torsion",
    "vanderwaals",
    "94s/outofplane",
    "94s/torsion",
    "94s/torsionPlus"
  };
  private static final int[] COUNTS = {
    2342, 95, 498, 58, 493, 18, 99, 30, 25, 117, 99, 282, 926, 95, 117, 926, 930
  };

  private static Object parse(String kind, String text) {
    return switch (kind) {
      case "int" -> Integer.valueOf(text);
      case "float" -> new BigDecimal(text).doubleValue();
      case "char" -> {
        assertEquals(3, text.length());
        assertEquals(39, text.charAt(0));
        assertEquals(39, text.charAt(2));
        yield text.charAt(1);
      }
      default -> throw new IllegalArgumentException(kind);
    };
  }

  @Test
  void allPackagedTables() throws Exception {
    int cells = 0, rows = 0;
    var t = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    for (int i = 0; i < FILES.length; i++) {
      String name = FILES[i] + ".csv";
      var lines = Files.readAllLines(ROOT.resolve(name));
      String[] columns = lines.get(1).split(",", -1);
      int count = COUNTS[i];
      assertEquals(count, Integer.parseInt(lines.get(0)), name);
      assertEquals(count + 2, lines.size(), name);
      String path = RES + name;
      Object[][] parsed = Csv.readFile(path);
      assertEquals(count, parsed.length, name);
      int[][] integers =
          Arrays.stream(columns).allMatch("int"::equals) ? Csv.readIntsFile(path) : null;
      Searchable exposed =
          switch (FILES[i]) {
            case "atom" -> new Atom(t, path);
            case "angle" -> new Angle(t, path);
            case "torsion", "94s/torsion", "94s/torsionPlus" -> new Torsion(t, path);
            default -> null;
          };
      if (exposed != null) assertEquals(count, exposed.length());
      for (int r = 0; r < count; r++) {
        String[] values = lines.get(r + 2).split(",", -1);
        assertEquals(columns.length, values.length);
        assertEquals(columns.length, parsed[r].length);
        for (int col = 0; col < columns.length; col++) {
          Object expected = parse(columns[col], values[col]);
          assertEquals(expected, parsed[r][col], name);
          if (integers != null) assertEquals(expected, integers[r][col]);
          if (exposed != null) assertEquals(((Number) expected).intValue(), exposed.get(r, col));
          cells++;
        }
        rows++;
      }
    }
    assertEquals(7150, rows);
    assertEquals(46405, cells);
  }

  @Test
  void boxedAndIntegerBoundaries() {
    var first = Csv.readFile(RES + "atom.csv");
    first[0][0] = -9;
    assertEquals(1, Csv.readFile(RES + "atom.csv")[0][0]);
    assertEquals(1, Csv.readIntsFile(RES + "atom.csv")[0][0]);
    assertThrows(ClassCastException.class, () -> Csv.readIntsFile(RES + "bond.csv"));
    assertThrows(NullPointerException.class, () -> Csv.readFile(RES + "absent.csv"));
    Object a = new Object(), b = new Object();
    assertSame(a, Torsion.s(a, b));
    assertNull(Torsion.s(null, b));
  }
}
