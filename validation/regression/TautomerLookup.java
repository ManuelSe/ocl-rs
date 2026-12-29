import static com.actelion.research.chem.StructureSearchSpecification.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

class TautomerLookup {
  static final String[] ROWS = {
    "N#CC(C)C",
    "N=C=C(C)C",
    "[15N]#CC(C)C",
    "NC=C(C)C",
    "N#CCCC",
    "N#CC[C@H](F)Cl",
    "N=C=C[C@H](F)Cl",
    "NC#C[C@H](F)Cl",
    "N#CC[C@@H](F)Cl",
    "N=C=C[C@@H](F)Cl",
    "NC#C[C@@H](F)Cl",
    "C[C@H](O)CCl",
    "C[C@@H](O)CCl"
  };

  static StereoMolecule parse(String text) {
    var parser = new SmilesParser();
    parser.setRandomSeed(40);
    return Objects.requireNonNull(parser.parseMolecule(text));
  }

  static void check(boolean ok, String label) {
    if (!ok) throw new AssertionError(label);
  }

  private record Source(long[] stereo, long[] plain) implements StructureSearchDataSource {
    public boolean isSupportedSearchType(StructureSearchSpecification q) {
      return q.isTautomerSearch() || q.isNoStereoTautomerSearch();
    }

    public int getRowCount() {
      return ROWS.length;
    }

    public int getStructureCount(int row) {
      return 1;
    }

    public int getDescriptorColumn(String s) {
      return -1;
    }

    public long getTautomerCode(int row, int i, boolean largest) {
      check(!largest && i == 0, "row policy");
      return stereo[row];
    }

    public long getNoStereoTautomerCode(int row, int i, boolean largest) {
      check(!largest && i == 0, "row policy");
      return plain[row];
    }

    public long getNoStereoCode(int row, int i, boolean largest) {
      throw new AssertionError();
    }

    public long getBackboneCode(int row, int i, boolean largest) {
      throw new AssertionError();
    }

    public byte[] getIDCode(int row, int i, boolean largest) {
      throw new AssertionError();
    }

    public Object getDescriptor(int column, int row, int i, boolean largest) {
      throw new AssertionError();
    }
  }

  static int[] search(Source db, int query, int type) {
    byte[] id = parse(ROWS[query]).getIDCode().getBytes(StandardCharsets.UTF_8);
    var q = new StructureSearchSpecification(type, new byte[][] {id}, null, null, 0);
    q.setLargestFragmentOnly(false);
    var engine = new StructureSearch(q, db, null, null, null);
    engine.setTimeLimit(0);
    int[] hits = engine.start();
    check("successful".equals(engine.getCompletionStatus()), "search");
    Arrays.sort(hits);
    return hits;
  }

  // Families share a nitrogen-carbon-carbon framework. The remaining stereocenter is outside this
  // motif.
  static int family(int row, boolean plain) {
    if (row < 2) return 0;
    if (row <= 4) return row;
    if (row <= 10) return row < 8 || plain ? 5 : 8;
    return plain ? 11 : row;
  }

  static boolean legacyZero(int row) {
    return switch (row) {
      case 0, 2, 4, 5, 7, 8, 10 -> true;
      default -> false;
    };
  }

  public static void main(String[] args) throws Exception {
    Path file = Path.of(args[0]);
    var db = new Source(new long[ROWS.length], new long[ROWS.length]);
    if (args.length == 1) {
      List<String> rows = new ArrayList<>();
      for (String s : ROWS)
        rows.add(
            s
                + " "
                + CanonizerUtil.getTautomerHash(parse(s), false)
                + " "
                + CanonizerUtil.getNoStereoTautomerHash(parse(s), false));
      Files.write(file, rows, StandardOpenOption.CREATE_NEW);
      return;
    }
    var lines = Files.readAllLines(file);
    check(lines.size() == ROWS.length, "length");
    for (int i = 0; i < ROWS.length; i++) {
      String[] fields = lines.get(i).split(" ");
      check(fields[0].equals(ROWS[i]), "input");
      db.stereo[i] = Long.parseLong(fields[1]);
      db.plain[i] = Long.parseLong(fields[2]);
    }
    check(
        args.length == 3 && Set.of("legacy", "corrected").containsAll(List.of(args[1], args[2])),
        "file writer reader");
    int missing = 0;
    for (int type : new int[] {TYPE_TAUTOMER, TYPE_TAUTOMER_NO_STEREO})
      for (int i = 0; i < ROWS.length; i++) {
        var hits = search(db, i, type);
        var expected = new ArrayList<Integer>();
        boolean plain = type == TYPE_TAUTOMER_NO_STEREO;
        for (int row = 0; row < ROWS.length; row++) {
          if (family(i, plain) != family(row, plain)) continue;
          // Old labels count only double bonds, so the nitrile and aminoalkyne have zero.
          if ((args[1].equals("legacy") && legacyZero(row))
              == (args[2].equals("legacy") && legacyZero(i))) expected.add(row);
        }
        check(
            Arrays.equals(hits, expected.stream().mapToInt(x -> x).toArray()),
            "hits " + i + " " + Arrays.toString(hits));
        if (Arrays.binarySearch(hits, i) < 0) missing++;
        System.out.println(type + " " + i + " " + Arrays.toString(hits));
      }
    System.out.println("self misses " + missing);
  }
}
