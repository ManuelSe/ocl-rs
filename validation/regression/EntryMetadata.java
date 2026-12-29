import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;

class EntryMetadata {
  static void check(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  static final Map<String, Integer> misses = new LinkedHashMap<>();

  static void record(String key, boolean ok) {
    misses.merge(key, ok ? 0 : 1, Integer::sum);
  }

  static BufferedReader input(String s) {
    return new BufferedReader(new StringReader(s));
  }

  static final String ATOM =
      "HETATM   41  C1  TST A   1       2.000  -3.000   5.000  1.00 12.00           C  ";
  static final String HEADER =
      String.format(Locale.ROOT, "HEADER    %-40s17-APR-24   5QRS%n", "SYNTHETIC METADATA");
  static final String R1 = "DBREF  5QRS A    1     2  PDB    5QRS     REF_A            1      2";
  static final String R2 = "DBREF1 5QRS B    1     3  UNIMES               REF_B";
  static final String R3 = "DBREF2 5QRS B     OTHER                                1           3";
  static final int[] SERIAL = {7, 21, 105};
  static final double[][][] MATRIX = {
    {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}},
    {{0, -1, 0, 8}, {1, 0, 0, -3}, {0, 0, 1, 2}},
    {{-1, 0, 0, -4}, {0, 1, 0, 6}, {0, 0, -1, .5}}
  };
  static final double[][] RESULT = {{2, -3, 5}, {11, -1, 7}, {-6, 3, -4.5}};

  static boolean point(AtomRecord p) {
    return p.getSerialId() == 41
        && p.getAtomicNo() == 6
        && p.getX() == 2
        && p.getY() == -3
        && p.getZ() == 5;
  }

  static boolean operators(PDBFileEntry entry, int[] order) {
    var rows = List.of(entry.getMtrix1(), entry.getMtrix2(), entry.getMtrix3());
    var p = entry.getAtomRecords().get(0);
    // PDB ModelParser negates file Y and Z, whereas the transformation records stay in file axes.
    check(
        p.getSerialId() == 41
            && p.getAtomicNo() == 6
            && p.getX() == 2
            && p.getY() == 3
            && p.getZ() == -5);
    for (int r = 0; r < 3; r++) {
      var list = rows.get(r);
      if (list.size() != order.length) return false;
      for (int j = 0; j < order.length; j++) {
        int k = order[j];
        String[] a = list.get(j).trim().split("\\s+");
        check(a.length == 6 && Integer.parseInt(a[0]) == SERIAL[k] && a[5].equals("1"));
        double v =
            Double.parseDouble(a[1]) * p.getX()
                - Double.parseDouble(a[2]) * p.getY()
                - Double.parseDouble(a[3]) * p.getZ()
                + Double.parseDouble(a[4]);
        check(v == RESULT[k][r]);
      }
    }
    return true;
  }

  static void optional(PDBFileEntry e, boolean named, String prefix) {
    if (named) check("CARBON".equals(e.getName("TST")) && "C".equals(e.getFormula("TST")));
    boolean printable;
    try {
      printable = e.toString().contains("title='" + e.getTitle() + "'");
    } catch (NullPointerException failure) {
      check(failure.getStackTrace()[0].getMethodName().equals("getRemarks"));
      printable = false;
    }
    record(prefix + "Print", printable);
    boolean absent = false;
    try {
      var ids = e.getNameIDs();
      check(ids.equals(named ? List.of("TST") : List.of()));
      ids.add("ZZZ");
      check(!e.getNameIDs().contains("ZZZ"));
      check(
          e.getSynonymIDs().isEmpty()
              && e.getSynonyms("absent") == null
              && e.getRemark(12) == null);
      check(e.getSiteIDs().isEmpty() && e.getSite("TST") == null);
      check(e.getRemarks().isEmpty());
      check(e.toString().contains("title='" + e.getTitle() + "'"));
      absent = true;
    } catch (NullPointerException failure) {
      check(failure.getStackTrace()[0].getClassName().equals(PDBFileEntry.class.getName()));
    }
    record(prefix + "Read", absent);
    e.setRemarks(new HashMap<>(Map.of(8, "eight", 1, "one")));
    check(e.getRemarks().equals(List.of(1, 8)) && e.getRemark1().equals("one"));
    String text = e.toString();
    check(
        text.indexOf("remark1='one'") < text.indexOf("remark8='eight'")
            && text.contains("remark1='one'"));
    e.setRemarks(null);
  }

  static void pdb() throws Exception {
    var parser = new PDBFileParser();
    var parsed = new ArrayList<PDBFileEntry>();
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++)
        if (a != b)
          for (int flags = 0; flags < 4; flags++) {
            boolean named = (flags & 1) != 0, caveat = (flags & 2) != 0;
            int[] order = {a, b, 3 - a - b};
            var s = new StringBuilder(HEADER).append("TITLE     AXES\nSPLIT      5QRT 5QRU\n");
            if (caveat) s.append("CAVEAT     5QRS    VERIFY AXES\n");
            s.append(
                R2
                    + "\n"
                    + R3
                    + "\n"
                    + R1
                    + "\n"
                    + R2.replace(" B ", " C ")
                    + "\n"
                    + R3.replace(" B ", " C ")
                    + "\n");
            if (named) s.append("HETNAM     TST CARBON\nFORMUL   1  TST    C\n");
            for (int k : order)
              for (int r = 0; r < 3; r++) {
                var x = MATRIX[k][r];
                s.append(
                    String.format(
                        Locale.ROOT,
                        "MTRIX%d %3d%10.6f%10.6f%10.6f     %10.5f    1%n",
                        r + 1,
                        SERIAL[k],
                        x[0],
                        x[1],
                        x[2],
                        x[3]));
              }
            s.append(ATOM + "\nEND\n");
            var e = parser.parse(input(s.toString()));
            check("AXES".equals(e.getTitle()) && e.isEnd() && e.getAtomRecords().size() == 1);
            record(
                "date",
                "5QRS".equals(e.getID())
                    && new GregorianCalendar(2024, Calendar.APRIL, 17)
                        .getTime()
                        .equals(e.getDateDeposition()));
            record(
                "routing",
                "5QRT 5QRU".equals(e.getSplit())
                    && Objects.equals(e.getCaveat(), caveat ? "5QRS    VERIFY AXES" : null));
            record(
                "refs",
                List.of(R1.substring(7)).equals(e.getDBRef())
                    && List.of(R2, R3, R2.replace(" B ", " C "), R3.replace(" B ", " C "))
                        .equals(e.getDBRef1DBRef2()));
            record("operators", operators(e, order));
            optional(e, named, "pdb");
            parsed.add(e);
            var blank = parser.parse(input(ATOM + "\nEND\n"));
            check(
                blank.getMtrix1() == null
                    && blank.getDBRef() == null
                    && blank.getDBRef1DBRef2() == null
                    && blank.getHmId_Name() == null
                    && blank.getCaveat() == null
                    && blank.getID() == null);
          }
    check("CARBON".equals(parsed.get(1).getName("TST")));
  }

  static String table(boolean folded, boolean sparse) {
    String fields =
        "group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_seq_id Cartn_x"
            + " Cartn_y Cartn_z"
            + (sparse ? "" : " pdbx_PDB_ins_code occupancy B_iso_or_equiv");
    var text = new StringBuilder("loop_\n");
    for (String name : fields.split(" ")) text.append("_atom_site." + name + "\n");
    String row =
        "HETATM 41 C C1 TST A " + (sparse ? "?" : "1") + " 2 -3 5" + (sparse ? "" : " Q 0.75 12");
    return (folded ? text.toString().toUpperCase(Locale.ROOT) : text.toString()) + row + "\n#\n";
  }

  static final Map<Integer, String> errors = new TreeMap<>();

  static void cif() throws Exception {
    for (int mask = 0; mask < 16; mask++) {
      boolean leading = (mask & 1) != 0,
          folded = (mask & 2) != 0,
          sparse = (mask & 4) != 0,
          date = (mask & 8) != 0;
      String status =
          date
              ? "_pdbx_database_status.recvd_initial_deposition_date 2024-04-17"
              : "_pdbx_database_status.status_code REL";
      String title = folded ? "_CITATION.TITLE\n;Axes\n  # lower\n;" : "_citation.title 'Axes'";
      String source =
          "data_Axes\n"
              + (leading ? "#\n" : "")
              + status
              + "\n#\n_entry.id 5QrS\n#\n"
              + title
              + "\n#\n"
              + table(folded, sparse)
              + "_struct_keywords.text 'After table'\n#\n";
      String key = (folded ? "case" : "plain") + (sparse ? "Sparse" : "Full");
      PDBFileEntry e;
      try {
        e = MMCIFParser.parse(input(source));
      } catch (NullPointerException
          | IOException
          | IndexOutOfBoundsException
          | NumberFormatException problem) {
        record(key, false);
        errors.put(mask, problem.getClass().getSimpleName());
        continue;
      }
      boolean ok =
          "5QrS".equals(e.getID())
              && "After table".equals(e.getKeywords())
              && Objects.equals(e.getTitle(), folded ? "Axes\n  # lower" : "Axes")
              && Objects.equals(
                  e.getDateDeposition(),
                  date ? new GregorianCalendar(2024, Calendar.APRIL, 17).getTime() : null);
      if (e.getAtomRecords() == null || e.getAtomRecords().size() != 1) ok = false;
      else {
        var p = e.getAtomRecords().get(0);
        ok &=
            point(p)
                && p.getOccupancy() == (sparse ? 1 : .75)
                && p.getInsertionCode().equals(sparse ? "." : "Q")
                && p.getLabelSeqID() == (sparse ? 0 : 1);
      }
      record(key, ok);
    }
    var plain =
        MMCIFParser.parse(
            input(
                "data_Axes\n#\n_entry.id 5QrS\n#\n_citation.title 'Axes'\n#\n"
                    + table(false, false)));
    check(point(plain.getAtomRecords().get(0)));
    optional(plain, false, "cif");
  }

  static void controls() throws Exception {
    String base = "data_Axes\n#\n_entry.id Mixed\n#\n" + table(false, false);
    // Numeric values are preserved as supplied, including an explicit zero.
    var zero = MMCIFParser.parse(input(base.replace("0.75 12", "0.00 12")));
    check(zero.getAtomRecords().get(0).getOccupancy() == 0.);
    for (String s : List.of(base.replace("2 -3 5", "2 bad 5"), base.replace("0.75 12", "bad 12"))) {
      try {
        MMCIFParser.parse(input(s));
        throw new AssertionError();
      } catch (NumberFormatException expected) {
        check(expected.getMessage().contains("bad"));
      }
    }
    // A missing column and an explicit missing-value token exercise different paths.
    for (String s : List.of("? 12", ". 12", "0.75 ?", "0.75 .")) {
      try {
        MMCIFParser.parse(input(base.replace("0.75 12", s)));
        throw new AssertionError();
      } catch (NumberFormatException expected) {
        check(expected.getMessage().contains(s.contains("?") ? "?" : "."));
      }
    }
    // Isolate absent columns from '?' sequence handling and case folding.
    String without = table(false, true).replace("A ? 2", "A 1 2");
    try {
      var p = MMCIFParser.parse(input("data_Axes\n#\n" + without)).getAtomRecords().get(0);
      record("omitted", point(p) && p.getOccupancy() == 1 && ".".equals(p.getInsertionCode()));
    } catch (ArrayIndexOutOfBoundsException ex) {
      record("omitted", false);
    }
    var grouped =
        new PDBFileParser().parse(input("TITLE     AXES\n" + R1 + "\n" + ATOM + "\nEND\n"));
    check(grouped.getDBRef().equals(List.of(R1.substring(7))) && grouped.getDBRef1DBRef2() == null);
  }

  static void expect(String id, int count) {
    if (misses.get(id) != count)
      throw new AssertionError(id + " " + misses.get(id) + " expected " + count);
  }

  public static void main(String[] args) throws Exception {
    pdb();
    cif();
    controls();
    System.out.println(misses + " " + errors);
    if (args.length == 0) return;
    int mask = Integer.parseInt(args[0]);
    boolean fields = (mask & 1) != 0,
        header = (mask & 2) != 0,
        entry = (mask & 4) != 0,
        names = (mask & 8) != 0,
        missing = (mask & 16) != 0;
    String lang = Locale.getDefault(Locale.Category.FORMAT).getLanguage();
    check(lang.equals("en") || lang.equals("fr"));
    expect("date", lang.equals("en") || header ? 0 : 24);
    expect("operators", header ? 0 : 24);
    expect("routing", fields ? 0 : 12);
    expect("refs", fields ? 0 : 24);
    expect("pdbPrint", entry ? 0 : 24);
    expect("cifPrint", entry ? 0 : 1);
    expect("pdbRead", entry ? 0 : 24);
    expect("cifRead", entry ? 0 : 1);
    expect("plainFull", !missing ? 2 : names ? 0 : 1);
    expect("plainSparse", !missing ? 4 : names ? 0 : 1);
    expect("caseFull", !names ? 4 : missing ? 0 : 2);
    expect("caseSparse", names && missing ? 0 : 4);
    expect("omitted", missing ? 0 : 1);
    for (int i = 0; i < 16; i++) {
      String failure = null;
      if (i < 8 && !missing && (names || (i & 1) != 0)) failure = "NullPointerException";
      else if (!names && (i & 2) != 0) failure = "IOException";
      else if (!missing && (i & 4) != 0) failure = "NumberFormatException";
      check(Objects.equals(failure, errors.get(i)));
    }
  }
}
