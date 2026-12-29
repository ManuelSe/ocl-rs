import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.Mol2FileParser;
import java.io.StringReader;
import java.io.StringWriter;
import java.util.List;
import java.util.Locale;

public class Mol2CoordinateSweep {
  static final double[] VALUES = {
    -10000, -9999.9999, -1000, -999.9999, 0, 999.9999, 1000, 9999.9999, 10000
  };
  static final Mol2FileParser parser = new Mol2FileParser();

  static String save(Molecule3D m) throws Exception {
    var out = new StringWriter();
    parser.save(m, out);
    return out.toString();
  }

  static boolean raw(String row, double x, double y, double z) {
    var f = row.trim().split("\\s+");
    if (f.length != 9
        || !f[0].equals("1")
        || !f[1].equals("C1")
        || !f[5].equals("C")
        || !f[6].equals("1")
        || !f[7].equals("RES")) return false;
    try {
      return Double.parseDouble(f[2]) == x
          && Double.parseDouble(f[3]) == -y
          && Double.parseDouble(f[4]) == -z
          && Double.parseDouble(f[8]) == -.125;
    } catch (NumberFormatException malformed) {
      return false;
    }
  }

  static boolean valid(Molecule3D m, double x, double y, double z) {
    return m != null
        && m.getAllAtoms() == 1
        && m.getAtomicNo(0) == 6
        && m.getAtomX(0) == x
        && m.getAtomY(0) == y
        && m.getAtomZ(0) == z
        && m.getPartialCharge(0) == -.125
        && "C1".equals(m.getAtomName(0))
        && "RES".equals(m.getAtomAmino(0))
        && "1".equals(m.getAtomChainId(0));
  }

  static boolean invalidNumber(Exception e) {
    return e.getMessage() != null && e.getMessage().startsWith("Invalid number at line 7:");
  }

  static void coordinates(Locale locale, boolean strict) throws Exception {
    Locale.setDefault(Locale.Category.FORMAT, locale);
    var m = new Molecule3D();
    m.addAtom(6);
    m.setAtomName(0, "C1");
    m.setAtomAmino(0, "RES");
    m.setAtomChainId(0, "1");
    m.setPartialCharge(0, -.125);
    m.ensureHelperArrays(Molecule.cHelperRings);
    int n = 0, malformed = 0, failed = 0, changed = 0;
    // Y and Z in this open interval fit the original writer's
    // nine printable characters. A leading space separates each value.
    int shortRejected = 0, shortRows = 0;
    for (double x : VALUES)
      for (double y : VALUES)
        for (double z : VALUES) {
          n++;
          boolean shortRow = y > -1000 && y < 10000 && z > -1000 && z < 10000;
          if (shortRow) shortRows++;
          m.getAtomCoordinates(0).set(x, y, z);
          String text = save(m);
          if (!valid(m, x, y, z)) throw new AssertionError("input changed");
          String row = text.split("@<TRIPOS>ATOM")[1].trim().split("\\R")[0];
          if (!raw(row, x, y, z)) malformed++;
          try {
            var copy = parser.load("point.mol2", new StringReader(text));
            if (!valid(copy, x, y, z)) changed++;
          } catch (Exception e) {
            if (strict || !invalidNumber(e)) throw e;
            failed++;
            if (shortRow) shortRejected++;
          }
        }
    System.out.printf(
        "%s points=%d wrongRow=%d rejected=%d changed=%d shortRejected=%d%n",
        locale, n, malformed, failed, changed, shortRejected);
    if (n != 729 || shortRows != 225 || strict && malformed + failed + changed != 0)
      throw new AssertionError();
  }

  static String record(int i, boolean comments) {
    return "@<TRIPOS>MOLECULE\nsample"
        + i
        + "\n1 0\nSMALL\nUSER_CHARGES\n@<TRIPOS>ATOM\n"
        + (comments ? "# measured point\n" : "")
        + "1 C1 "
        + i
        + " -1234.5678 2.0 C.3 1 RES -0.125\n@<TRIPOS>BOND\n";
  }

  static void selections(boolean strict) throws Exception {
    Locale.setDefault(Locale.Category.FORMAT, Locale.US);
    int n = 0, read = 0, write = 0, reload = 0, changed = 0, total = 0;
    for (boolean comments : new boolean[] {false, true}) {
      String text = record(1, comments) + record(2, comments) + record(3, comments);
      for (int start = 0; start < 3; start++)
        for (int end = start + 1; end <= 3; end++) {
          n++;
          List<Molecule3D> selected;
          try {
            selected = parser.loadGroup("sample.mol2", new StringReader(text), start, end);
          } catch (Exception e) {
            if (strict
                || !(comments ? invalidNumber(e) : start > 0 && e instanceof NullPointerException))
              throw e;
            read++;
            continue;
          }
          if (selected.size() != end - start) throw new AssertionError("range");
          for (int j = start; j < end; j++) {
            total++;
            var m = selected.get(j - start);
            if (!valid(m, j + 1, 1234.5678, -2) || !("sample" + (j + 1)).equals(m.getName()))
              throw new AssertionError("selection");
            int status = m.getHelperArrayStatus();
            String image;
            try {
              image = save(m);
            } catch (NullPointerException e) {
              if (strict) throw e;
              write++;
              continue;
            }
            if (m.getHelperArrayStatus() != status || !valid(m, j + 1, 1234.5678, -2))
              throw new AssertionError("input changed");
            Molecule3D copy;
            try {
              copy = parser.load("single.mol2", new StringReader(image));
            } catch (Exception e) {
              if (strict || !invalidNumber(e)) throw e;
              reload++;
              continue;
            }
            if (!valid(copy, j + 1, 1234.5678, -2) || !m.getName().equals(copy.getName()))
              changed++;
          }
        }
    }
    System.out.printf(
        "ranges=%d unreadable=%d unsaved=%d rejected=%d changed=%d%n",
        n, read, write, reload, changed);
    if (n != 12 || strict && (total != 20 || read + write + reload + changed != 0))
      throw new AssertionError();
  }

  public static void main(String[] args) throws Exception {
    boolean strict = args.length == 0;
    if (!strict && !List.of("observe").equals(List.of(args))) throw new IllegalArgumentException();
    String ok = "1 C1 1.5 -1234.5678 -2 C 1 RES -0.125";
    if (!raw(ok, 1.5, 1234.5678, 2)) throw new AssertionError();
    for (String bad :
        List.of(
            ok.replace(" -1234", "-1234"),
            ok.replace("-1234", "1234"),
            ok.replace("-2 ", "2 "),
            ok.replace("0.125", "0,125"),
            ok.replace("-0.125", "0.125")))
      if (raw(bad, 1.5, 1234.5678, 2)) throw new AssertionError("undetected corruption");
    Locale saved = Locale.getDefault(Locale.Category.FORMAT);
    try {
      coordinates(Locale.US, strict);
      coordinates(Locale.FRANCE, strict);
      selections(strict);
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, saved);
    }
  }
}
