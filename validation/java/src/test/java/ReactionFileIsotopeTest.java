import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.lang.management.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class ReactionFileIsotopeTest {
  private static final boolean PIN = true;
  private static final int[] MAP = {17, 3, 45, 19};
  private static final int[] IDS = {91, 4, 27, 15};
  private static final String[] SYMBOL = {"C", "O", "C", "C"};
  private static final int[] X = {0, 0, -2, 2}, Y = {0, 2, -1, -1};
  private static final String NAME = "Δ-13C";
  @TempDir Path dir;

  private static int[] order(int n, int rank) {
    var remaining = new ArrayList<Integer>();
    for (int i = 0; i < n; i++) remaining.add(i);
    var out = new int[n];
    for (int i = 0; i < n; i++) {
      out[i] = remaining.remove(rank % (n - i));
      rank /= n - i;
    }
    return out;
  }

  private static String table(int rank, boolean solid, int left, int right) {
    var s = new StringBuilder("M  V30 BEGIN CTAB\nM  V30 COUNTS 4 3 0 0 1\nM  V30 BEGIN ATOM\n");
    for (int i : order(4, rank % 24)) {
      s.append("M  V30 ").append(IDS[i]).append(' ').append(SYMBOL[i]).append(' ')
          .append(X[i]).append(' ').append(Y[i]).append(" 0 ").append(MAP[i]);
      int mass = i == 2 ? left : i == 3 ? right : 0;
      if (mass != 0) s.append(" MASS=").append(mass);
      s.append('\n');
    }
    s.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (int i : order(3, rank / 24)) {
      s.append("M  V30 ").append(42 - 7 * i).append(" 1 91 ").append(IDS[i + 1]);
      if (i == 0) s.append(" CFG=").append(solid ? 1 : 3);
      s.append('\n');
    }
    return s + "M  V30 END BOND\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/STEABS ATOMS=(1 91)\n"
        + "M  V30 END COLLECTION\nM  V30 END CTAB\n";
  }

  private static String record(int rank, int flips, int left, int right) {
    return "$RXN V3000\n" + NAME + "\n\n\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n"
        + table(rank, (flips & 1) == 0, left, right)
        + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n"
        + table(143 - rank, (flips & 2) == 0, left, right)
        + "M  V30 END PRODUCT\nM  END\n";
  }

  private static String example() {
    return record(0, 2, 13, 12);
  }

  private static void check(Reaction r, int flips, int left, int right) {
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    for (int side = 0; side < 2; side++) {
      var m = r.getMolecule(side);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(4, m.getAllAtoms());
      assertEquals(3, m.getAllBonds());
      int[] a = {-1, -1, -1, -1};
      for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) if (m.getAtomMapNo(j) == MAP[i]) a[i] = j;
        assertTrue(a[i] >= 0);
        assertEquals(i == 1 ? 8 : 6, m.getAtomicNo(a[i]));
        assertEquals(i == 2 ? left : i == 3 ? right : 0, m.getAtomMass(a[i]));
        assertEquals(i < 2 ? 1 : 3, m.getImplicitHydrogens(a[i]));
        assertEquals(0, m.getAtomCharge(a[i]));
        if (i != 0) assertEquals(1, m.getBondOrder(m.getBond(a[0], a[i])));
      }
      if (left == right) {
        assertEquals(cAtomParityNone, m.getAtomParity(a[0]));
        assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(a[0]));
      } else {
        // O toward viewer, H away. O, left methyl, right methyl run counterclockwise.
        boolean solid = (flips & (1 << side)) == 0;
        boolean s = solid == (left > right);
        boolean odd = (a[1] > a[2]) ^ (a[1] > a[3]) ^ (a[2] > a[3]);
        assertEquals((solid ^ odd) ? cAtomParity2 : cAtomParity1, m.getAtomParity(a[0]));
        assertEquals(s ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(a[0]));
        assertEquals(cESRTypeAbs, m.getAtomESRType(a[0]));
      }
    }
  }

  private static void standard(Reaction r) {
    check(r, 2, 13, 12);
  }

  @Test
  void permutations() throws Exception {
    var p = new RXNFileParser();
    for (int rank = 0; rank < 144; rank++)
      for (int flips = 0; flips < 4; flips++)
        for (int left : new int[] {12, 13}) {
          var text = record(rank, flips, left, 25 - left);
          var r = p.getReaction(text, true);
          assertEquals(NAME, r.getName());
          check(r, flips, left, 25 - left);
        }
  }

  @Test
  void priorityControls() throws Exception {
    var p = new RXNFileParser();
    for (int mass : new int[] {0, 12, 13})
      for (int flips = 0; flips < 4; flips++) check(p.getReaction(record(51, flips, mass, mass)), flips, mass, mass);
    var r = p.getReaction(example());
    standard(r);
    assertThrows(AssertionError.class, () -> check(r, 3, 13, 12));
    assertThrows(AssertionError.class, () -> check(r, 2, 12, 13));
    standard(p.getReaction(example().replace("MASS", "MA-\nM  V30 SS").replace("CFG", "C-\nM  V30 FG")));
  }

  @Test
  void exchange() throws Exception {
    var p = new RXNFileParser();
    for (int flips = 0; flips < 4; flips++) {
      for (int left : new int[] {12, 13}) {
        var r = p.getReaction(record(52, flips, left, 25 - left));
        for (String s : List.of(new RXNFileCreator(r).getRXNfile(), new RXNFileV3Creator(r).getRXNfile())) {
          check(p.getReaction(s, true), flips, left, 25 - left);
          check(p.getReaction(s), flips, left, 25 - left);
        }
        check(r, flips, left, 25 - left);
      }
    }
  }

  @Test
  void fileRoutes() throws Exception {
    var p = new RXNFileParser();
    for (boolean bom : new boolean[] {false, true}) {
      String input = bom ? "\ufeff" + example().replace("\n", "\r\n") : example();
      var f = Files.writeString(dir.resolve("probe.rxn"), input).toFile();
      for (var r : List.of(p.getReaction(f), p.getReaction(f, true))) {
        assertEquals(NAME, r.getName());
        standard(r);
      }
      var target = new Reaction();
      assertTrue(p.parse(target, f));
      standard(target);
      target = new Reaction();
      assertTrue(p.parse(target, f, true));
      standard(target);
    }
    var r = p.getReaction(example());
    var changed = new RXNFileV3Creator(r).getRXNfile().replace(" CFG=1", " CFG=3");
    var file = Files.writeString(dir.resolve("comment.rxn"), changed).toFile();
    standard(p.getReaction(file));
    check(p.getReaction(file, true), 3, 13, 12);
  }

  @Test
  void callerReader() throws Exception {
    var p = new RXNFileParser();
    for (boolean bad : new boolean[] {false, true}) {
      String text = bad ? "bad\n" : example();
      try (var br = new BufferedReader(new StringReader(text + "sentinel\n"))) {
        var r = new Reaction();
        if (bad) assertThrows(Exception.class, () -> p.parse(r, br, true));
        else {
          assertTrue(p.parse(r, br));
          standard(r);
          assertEquals("M  END", br.readLine());
        }
        assertEquals("sentinel", br.readLine());
      }
    }
  }
  private static boolean open(Path path) throws IOException {
    try (var entries = Files.list(Path.of("/proc/self/fd"))) {
      Path actual = path.toRealPath();
      for (var fd : entries.toList()) {
        try {
          if (Files.readSymbolicLink(fd).equals(actual)) return true;
        } catch (NoSuchFileException closed) {
          // A different file descriptor may have been closed since the listing.
        }
      }
    }
    return false;
  }

  private static long collections() {
    return ManagementFactory.getGarbageCollectorMXBeans().stream()
        .mapToLong(GarbageCollectorMXBean::getCollectionCount)
        .sum();
  }

  private static Reaction fileCall(RXNFileParser p, File file, int mode) throws Exception {
    if (mode == 0) return p.getReaction(file);
    if (mode == 1) return p.getReaction(file, true);
    var r = new Reaction();
    assertTrue(mode == 2 ? p.parse(r, file) : p.parse(r, file, true));
    return r;
  }

  @Test
  void ownedFiles() throws Exception {
    var p = new RXNFileParser();
    for (int mode = 0; mode < 4; mode++) {
      int call = mode;
      for (boolean bad : new boolean[] {false, true}) {
        boolean observed = false;
        for (int i = 0; i < 5 && !observed; i++) {
          Path path = Files.writeString(dir.resolve(mode + "-" + bad + "-" + i + ".rxn"),
              bad ? "bad\n" : example());
          long start = collections();
          if (bad) assertThrows(Exception.class, () -> fileCall(p, path.toFile(), call));
          else standard(fileCall(p, path.toFile(), call));
          if (Files.isDirectory(Path.of("/proc/self/fd"))) {
            boolean stillOpen = open(path);
            if (PIN && start != collections()) continue;
            assertEquals(PIN, stillOpen);
          }
          observed = true;
        }
        assertTrue(observed, "No descriptor observation without intervening garbage collection");
      }
    }
  }

  @Test
  void controlLines() throws Exception {
    var p = new RXNFileParser();
    for (String header : List.of("COUNTS 1  1", "COUNTS 1\t1", "  COUNTS 1 1 ", "coUnts 1 1")) {
      var r = new Reaction();
      var text = example().replace("COUNTS 1 1", header);
      if (PIN && header.startsWith("COUNTS")) {
        assertThrows(NumberFormatException.class, () -> p.parse(r, text, true));
      } else {
        assertEquals(!PIN, p.parse(r, text, true));
        if (!PIN) standard(r);
      }
    }
    for (String keyword : List.of("BEGIN REACTANT", "BEGIN PRODUCT", "END CTAB")) {
      for (String replacement : List.of(" " + keyword, keyword.replace(" ", "   "), keyword.toLowerCase(Locale.ROOT))) {
        String text = example().replace(keyword, replacement);
        var r = new Reaction();
        if (!PIN) {
          assertTrue(p.parse(r, text, true));
          standard(r);
        } else {
          try {
            assertTrue(p.parse(r, text, true));
            assertEquals(0, r.getProducts());
          } catch (Exception e) {
            // rxn-001 rejects an unrecognized role. With rxn-006 alone a missed CTAB
            // terminator is caught one step earlier, when the merged tables fail parsing.
            if (keyword.equals("END CTAB") && "Invalid RXN connection table".equals(e.getMessage()))
              assertEquals(0, r.getMolecules());
            else
              assertTrue(e.getMessage().matches("'M  V30 BEGIN (REACTANT|PRODUCT)' not found"));
          }
        }
      }
    }
  }

  @Test
  void standardHeader() throws Exception {
    var p = new RXNFileParser();
    standard(p.getReaction(example()));
    assertThrows(NumberFormatException.class,
        () -> p.parse(new Reaction(), example().replace("COUNTS 1 1", "COUNTS 1 bad")));
    assertFalse(p.parse(new Reaction(), example().replace("M  V30 COUNTS 1 1", "M V30 COUNTS 1 1")));
    String v2 = new RXNFileCreator(p.getReaction(example()), NAME).getRXNfile();
    v2 = v2.replaceFirst("(?m)^OCL_RXN_V1[.]0:.*$", "");
    for (String tag : List.of("$MOL", "M  END")) {
      for (int cut : new int[] {v2.indexOf(tag), v2.lastIndexOf(tag)}) {
        String truncated = v2.substring(0, cut);
        assertEquals(tag.equals("$MOL") ? "'$MOL' tag not found" : "'M  END' not found",
            assertThrows(Exception.class, () -> p.getReaction(truncated)).getMessage());
      }
    }
    var named = p.getReaction(v2);
    assertEquals(NAME, named.getName());
    standard(named);
    standard(p.getReaction(example()));
  }

  @Test
  void attributeKeys() throws Exception {
    var p = new RXNFileParser();
    for (String mass : List.of("mass", "MaSs")) {
      var r = p.getReaction(example().replace("MASS", mass));
      check(r, 2, PIN ? 0 : 13, PIN ? 0 : 12);
    }
    for (String key : List.of("cfg", "cFg")) {
      var r = p.getReaction(example().replace("CFG", key));
      if (!PIN) standard(r);
      else {
        for (int i = 0; i < 2; i++) {
          var m = r.getMolecule(i);
          m.ensureHelperArrays(cHelperCIP);
          int centre = i == 0 ? 0 : 3;
          assertEquals(17, m.getAtomMapNo(centre));
          assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(centre));
          assertEquals(cAtomParityUnknown, m.getAtomParity(centre));
        }
      }
    }
    var chloride = example().replace(" O 0 2 0 3", " Cl 0 2 0 3").replace("MASS", "mass");
    var m = p.getReaction(chloride).getReactant(0);
    assertEquals(17, m.getAtomicNo(1));
    assertEquals(PIN ? 0 : 13, m.getAtomMass(2));
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void localeCounts() throws Exception {
    var old = Locale.getDefault(Locale.Category.FORMAT);
    var p = new RXNFileParser();
    var r = p.getReaction(example());
    try {
      for (String locale : List.of("en-US", "ar-EG-u-nu-arab", "fa-IR-u-nu-arabext")) {
        Locale.setDefault(Locale.Category.FORMAT, Locale.forLanguageTag(locale));
        String s = new RXNFileV3Creator(r).getRXNfile();
        String one = !PIN || locale.startsWith("en") ? "1" : locale.startsWith("ar") ? "\u0661" : "\u06f1";
        assertEquals("M  V30 COUNTS " + one + " " + one, s.lines().skip(4).findFirst().orElseThrow());
        // Java accepts both native and ASCII digits. A self-round-trip alone misses the difference.
        standard(p.getReaction(s, true));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  @ResourceLock(Resources.SYSTEM_ERR)
  void invalidTable() throws Exception {
    var p = new RXNFileParser();
    String v2 = new RXNFileCreator(p.getReaction(example())).getRXNfile();
    var err = System.err;
    var messages = new ByteArrayOutputStream();
    try (var capture = new PrintStream(messages)) {
      System.setErr(capture);
      for (boolean v3 : new boolean[] {false, true}) {
        String good = v3 ? example() : v2;
        for (int side = 0; side < 2; side++) {
          String start = v3 ? "M  V30 BEGIN BOND" : "V2000";
          int at = side == 0 ? good.indexOf(start) : good.lastIndexOf(start);
          assertTrue(at >= 0);
          for (int i = 0; i < (v3 ? 1 : 5); i++) at = good.indexOf('\n', at) + 1;
          at += v3 ? "M  V30 42 ".length() : 6;
          int length = v3 ? 1 : 3;
          assertEquals("1", good.substring(at, at + length).trim());
          String text = good.substring(0, at) + "xyz" + good.substring(at + length);
          String table = v3 ? "\n\n\n  0  0  0  0  0  0              0 V3000\n"
              + text.substring(text.lastIndexOf("M  V30 BEGIN CTAB", at), text.indexOf("M  V30 END CTAB", at))
              + "M  V30 END CTAB\nM  END\n" : text.substring(text.lastIndexOf("$MOL", at) + 5);
          assertFalse(new MolfileParser().parse(new StereoMolecule(), table));
          var target = new Reaction();
          if (PIN) {
            assertTrue(p.parse(target, text, true));
            assertEquals(2, target.getMolecules());
            assertEquals(4, target.getMolecule(side).getAllAtoms());
            assertTrue(target.getMolecule(side).getAllBonds() < 3);
          } else {
            assertEquals("Invalid RXN connection table",
                assertThrows(Exception.class, () -> p.parse(target, text, true)).getMessage());
            assertEquals(side, target.getMolecules());
            assertThrows(Exception.class, () -> p.getReaction(text, true));
          }
          standard(p.getReaction(good, true));
        }
      }
    } finally {
      System.setErr(err);
    }
    assertTrue(messages.toString().contains("NumberFormatException"));
  }
}
