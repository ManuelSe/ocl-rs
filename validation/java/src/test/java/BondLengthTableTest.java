import static com.actelion.research.chem.conf.BondLengthSet.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.BondLengthSet;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class BondLengthTableTest {
  @TempDir Path dir;

  // bondlength-001. Fixed-depth lookup cannot reach row zero or rows beyond 8191.
  private static final boolean PIN = true;
  private static final Set<Integer> PI = Set.of(5, 6, 7, 8, 15, 16);
  private static final String[] SYMBOLS =
      ("? H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As"
           + " Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm"
           + " Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th"
           + " Pa U Np Pu Am Cm Bk Cf")
          .split(" ");

  private record Row(int id, float length, float sigma, int count) {
    int code() {
      return id / 16777216;
    }

    int left() {
      return id / 4096 % 4096;
    }

    int right() {
      return id % 4096;
    }

    String atom(int t) {
      return SYMBOLS[t / 32] + (PI.contains(t / 32) ? "pi" + (t / 8 % 4) : "") + "c" + (t % 8);
    }

    String label() {
      return switch (code()) {
            case 8 -> "d";
            case 9 -> "a1";
            case 10 -> "a2";
            default -> Integer.toString(code());
          }
          + atom(left())
          + atom(right());
    }

    int lookup(boolean reverse, boolean exact) {
      int a = reverse ? right() : left(), b = reverse ? left() : right();
      return getBondIndex(
          code() == 8 ? 2 : code() % 8,
          code() >= 8,
          code() == 8,
          a / 32,
          b / 32,
          a / 8 % 4,
          b / 8 % 4,
          a % 8,
          b % 8,
          exact);
    }
  }

  private static List<Row> rows() throws Exception {
    try (var in =
        new BufferedReader(
            new InputStreamReader(
                BondLengthSet.class.getResourceAsStream("/resources/cod/bondLengthData.txt"),
                StandardCharsets.UTF_8))) {
      assertEquals("6348", in.readLine());
      return in.lines()
          .map(
              line -> {
                String[] f = line.split("\t");
                assertEquals(4, f.length);
                return new Row(
                    Integer.parseInt(f[0]),
                    Float.parseFloat(f[1]),
                    Float.parseFloat(f[2]),
                    Integer.parseInt(f[3]));
              })
          .toList();
    }
  }

  @Test
  void shippedTable() throws Exception {
    var data = rows();
    assertEquals(6348, data.size());
    for (int z = 0; z <= 127; z++) assertEquals(PI.contains(z), isPiConsidered(z));
    // Initialize the table through a known non-boundary lookup before reading by index.
    assertEquals(1, data.get(1).lookup(false, true));
    int missing = 0, zero = 0;
    for (int i = 0; i < data.size(); i++) {
      var row = data.get(i);
      assertTrue(row.left() <= row.right());
      if (i != 0) assertTrue(data.get(i - 1).id < row.id);
      if (i != 0)
        for (boolean reverse : new boolean[] {false, true})
          for (boolean exact : new boolean[] {false, true})
            assertEquals(i, row.lookup(reverse, exact));
      assertEquals(row.label(), idToString(row.id));
      assertEquals(row.label(), getBondIDString(i));
      assertEquals(row.length, getBondLength(i));
      assertEquals(row.sigma, getBondStdDev(i));
      assertEquals((float) row.count, getBondCount(i));
      assertTrue(row.length > 0 && row.count >= 1);
      assertEquals(row.count == 1, row.sigma == -1);
      if (row.sigma == -1) missing++;
      else assertTrue(row.sigma >= 0);
      if (row.sigma == 0) zero++;
    }
    assertEquals(15, missing);
    assertEquals(198, zero);
    assertEquals(2.0005f, getBondLength(-1));
    assertEquals(1f, getBondStdDev(-1));
    assertEquals(0f, getBondCount(-1));
    assertEquals("unknown", idToString(-1));
    assertEquals("unknown", getBondIDString(-1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> getBondLength(data.size()));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> getBondStdDev(-2));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> getBondCount(data.size()));
  }

  private static StereoMolecule ethane() {
    var mol = new StereoMolecule();
    mol.addBond(mol.addAtom(6), mol.addAtom(6), Molecule.cBondTypeSingle);
    return mol;
  }

  private static void restore() {
    setCustomDataFile(null);
    assertEquals(4937, getBondIndex(1, false, false, 6, 6, 0, 0, 1, 1, true));
  }

  @Test
  void customSnapshots() throws Exception {
    var file = dir.resolve("table.txt");
    var mol = ethane();
    var old = new BondLengthSet(mol);
    try {
      Files.writeString(file, "2\n131168\t1.9\t0.04\t10\n17567937\t1.625\t0.125\t17\n");
      setCustomDataFile(file.toString());
      var changed = new BondLengthSet(mol);
      assertEquals(1, getBondIndex(mol, 0, true));
      assertEquals(17f, getBondCount(1));
      assertEquals(1.625f, changed.getLength(0));
      assertEquals(.125f, changed.getStdDev(0));
      Files.writeString(file, "0\n");
      setCustomDataFile(file.toString());
      var absent = new BondLengthSet(mol);
      assertEquals(-1, getBondIndex(mol, 0));
      assertEquals(1.5f, absent.getLength(0));
      assertEquals(.1f, absent.getStdDev(0));
      assertEquals(1.625f, changed.getLength(0));
      assertEquals(1.5229f, old.getLength(0));
    } finally {
      restore();
    }
  }

  @Test
  void searchBounds() throws Exception {
    var first = rows().getFirst();
    assertEquals(131168, first.id);
    for (boolean reverse : new boolean[] {false, true})
      for (boolean exact : new boolean[] {false, true})
        assertEquals(PIN ? (exact ? -1 : 117) : 0, first.lookup(reverse, exact));
    for (boolean reverse : new boolean[] {false, true}) {
      var hydride = new StereoMolecule();
      hydride.addAtom(reverse ? 3 : 1);
      hydride.addAtom(reverse ? 1 : 3);
      hydride.addBond(0, 1, Molecule.cBondTypeMetalLigand);
      var cache = new BondLengthSet(hydride);
      assertEquals(131168, getBondID(hydride, 0, 2));
      assertEquals(PIN ? -1 : 0, getBondIndex(hydride, 0, true));
      assertEquals(PIN ? 117 : 0, getBondIndex(hydride, 0));
      assertEquals(PIN ? 1.9935f : 1.9217f, cache.getLength(0));
      assertEquals(PIN ? .13164f : .079447f, cache.getStdDev(0));
      assertEquals(cache.getLength(0), lookupBondLength(hydride, 0));
    }

    var file = dir.resolve("bounds.txt");
    try {
      Files.writeString(file, "1\n17567937\t1.625\t0.125\t17\n");
      setCustomDataFile(file.toString());
      var mol = ethane();
      var singleton = new BondLengthSet(mol);
      assertEquals(PIN ? -1 : 0, getBondIndex(mol, 0));
      assertEquals(PIN ? 1.5f : 1.625f, singleton.getLength(0));
      assertEquals(PIN ? .1f : .125f, singleton.getStdDev(0));

      // Unique sorted keys for all unordered pairs of 100 labels at two bond orders.
      var entries = new ArrayList<Row>();
      var text = new StringBuilder("10100\n");
      for (int order = 1; order <= 2; order++)
        for (int x = 1; x <= 100; x++)
          for (int y = x; y <= 100; y++) {
            int id = (order * 4096 + x * 32 + 1) * 4096 + y * 32 + 1;
            entries.add(new Row(id, 1.25f, .05f, 12));
            text.append(id).append("\t1.25\t0.05\t12\n");
          }
      Files.writeString(file, text);
      setCustomDataFile(file.toString());
      for (int i = 0; i < entries.size(); i++) {
        int expected = PIN && (i == 0 || i >= 8192) ? -1 : i;
        assertEquals(expected, entries.get(i).lookup(false, true));
        assertEquals(expected, entries.get(i).lookup(true, true));
      }
    } finally {
      restore();
    }
  }
}
