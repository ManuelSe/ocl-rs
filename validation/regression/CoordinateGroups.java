import static com.actelion.research.chem.io.pdb.parser.StructureAssembler.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;

/** Synthetic coordinate records only. No structure files or templates supplied. */
class CoordinateGroups {
  static void check(boolean ok, String context) {
    if (!ok) throw new AssertionError(context);
  }

  static final boolean[] FLAGS = {false, true};
  static final String[] ORDERS = {"AZOWD", "AZWOD", "AWOZD", "AWZOD", "AOWZD", "AOZWD"};
  static final String[] TIES = {
    "AZWD", "AWZD", "WZAD", "ZWAD", "AZOD", "AOZD", "OZAD", "ZOAD", "ZAWD", "WAZD", "ZAOD", "OAZD"
  };

  // A = generic ATOM, O = generic HETATM oxygen, W = water, D = distant water, Z = zinc.
  private record Site(char role, int serial, String residue, int x, int y, int z) {
    Site(char role, int serial, boolean close) {
      this(
          role,
          serial,
          switch (role) {
            case 'Z' -> "ZN";
            case 'A' -> "UNK";
            case 'W', 'D' -> "HOH";
            default -> "LIG";
          },
          3125
              + switch (role) {
                case 'A' -> close ? -1260 : -15000;
                case 'O' -> 1260;
                default -> 0;
              },
          -1250
              + switch (role) {
                case 'A' -> -1680;
                case 'O' -> 1680;
                default -> 0;
              },
          2250
              + switch (role) {
                case 'W' -> 2100;
                case 'D' -> 7000;
                default -> 0;
              });
    }

    String line() {
      String element = role == 'Z' ? "ZN" : "O";
      String text =
          String.format(
              Locale.ROOT,
              "%-6s%5d %4s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  ",
              role == 'A' ? "ATOM" : "HETATM",
              serial,
              element,
              residue,
              (int) role,
              x * .001,
              y * .001,
              z * .001,
              1.,
              15.,
              element);
      check(text.length() == 80, "record width");
      return text + "\n";
    }

    void verify(Molecule3D m, int i) {
      check(
          m.getAtomicNo(i) == (role == 'Z' ? 30 : 8) && residue.equals(m.getAtomAmino(i)),
          "record " + role);
      check(m.getResSequence(i) == role && "A".equals(m.getAtomChainId(i)), "site " + role);
      check(
          Math.abs(m.getAtomX(i) - x * .001) < 1e-6
              && Math.abs(m.getAtomY(i) + y * .001) < 1e-6
              && Math.abs(m.getAtomZ(i) + z * .001) < 1e-6,
          "coordinates " + role);
    }
  }

  private static String signature(
      String order,
      boolean close,
      boolean recorded,
      boolean detached,
      boolean assign,
      boolean reversed)
      throws Exception {
    Site[] sites = new Site[order.length() + 1];
    for (int i = 1; i < sites.length; i++) sites[i] = new Site(order.charAt(i - 1), i, close);
    var text = new StringBuilder();
    // Retain ATOM before all HETATM lines independently of the numeric serial.
    text.append(sites[order.indexOf('A') + 1].line());
    for (int i = 1; i < sites.length; i++) if (sites[i].role != 'A') text.append(sites[i].line());
    if (recorded)
      for (char role : order.toCharArray())
        if (role == 'O' || role == 'W' || (close && role == 'A')) {
          int z = order.indexOf('Z') + 1, o = order.indexOf(role) + 1;
          text.append(String.format(Locale.ROOT, "CONECT%5d%5d%nCONECT%5d%5d%n", z, o, o, z));
        }
    var entry = new PDBFileParser().parse(new BufferedReader(new StringReader(text + "END\n")));
    if (reversed) Collections.reverse(entry.getAtomRecords());
    var groups = entry.extractMols(detached, assign);
    var found = new TreeSet<Character>();
    var parts = new TreeSet<String>();
    for (var key : groups.keySet())
      for (var m : groups.get(key)) {
        var roles = new TreeSet<Character>();
        for (int i = 0; i < m.getAllAtoms(); i++) {
          var s = sites[m.getAtomSequence(i)];
          s.verify(m, i);
          check(found.add(s.role), "duplicate " + s.role);
          roles.add(s.role);
        }
        var edges = new TreeSet<Character>();
        for (int i = 0; i < m.getAllBonds(); i++) {
          char a = sites[m.getAtomSequence(m.getBondAtom(0, i))].role;
          char b = sites[m.getAtomSequence(m.getBondAtom(1, i))].role;
          check(
              (a == 'Z' || b == 'Z')
                  && m.getBondOrder(i) == 0
                  && m.getBondType(i) == Molecule.cBondTypeMetalLigand,
              "edge type");
          check(edges.add(a == 'Z' ? b : a), "duplicate edge");
        }
        String kind =
            switch (key) {
              case PROTEIN_GROUP -> "P";
              case SOLVENT_GROUP -> "S";
              case LIGAND_GROUP -> "L";
              default -> throw new AssertionError(key);
            };
        StringBuilder part = new StringBuilder(kind);
        roles.forEach(part::append);
        part.append('/');
        edges.forEach(part::append);
        if (m.isCovalentLigand()) part.append('+');
        parts.add(part.toString());
      }
    check(
        found.size() == order.length() && parts.contains("SD/"),
        "record retention " + order + parts);
    return String.join(" ", parts);
  }

  public static void main(String[] args) throws Exception {
    // The survey numbers record legacy outputs. Only the pooled mode requires every assignment.
    int[] expectedCounts =
        switch (args[0]) {
          case "legacy" -> new int[] {96, 24};
          case "assignment" -> new int[] {48, 48};
          case "solvent" -> new int[] {72, 0};
          case "pooled" -> new int[] {0, 0};
          default -> throw new IllegalArgumentException("legacy | assignment | solvent | pooled");
        };
    boolean full = args[0].equals("pooled");
    int total = 0, mismatches = 0, collapse = 0, excluded = 0;
    for (boolean recorded : FLAGS)
      for (boolean detached : FLAGS)
        for (boolean assign : FLAGS)
          for (boolean reversed : FLAGS) {
            for (boolean close : FLAGS)
              for (String order : ORDERS) {
                String observed = signature(order, close, recorded, detached, assign, reversed);
                String expected =
                    !close ? "LOWZ/OW PA/ SD/" : detached ? "LOWZ/OW+ PA/ SD/" : "PAOWZ/AOW SD/";
                total++;
                if (!observed.equals(expected)) {
                  mismatches++;
                  if (observed.contains("SOWZ/")) collapse++;
                  check(!full, order + " " + observed + " vs " + expected);
                }
              }
            for (String order : TIES) {
              String observed = signature(order, true, recorded, detached, assign, reversed);
              // Characterize the tie, with no claim that one grouping is chemically preferable.
              boolean first = order.startsWith("A") || order.startsWith("ZA") || recorded;
              boolean water = order.contains("W");
              String expected;
              if (first && !detached) expected = water ? "PAWZ/AW SD/" : "PAOZ/AO SD/";
              else if (water) expected = "PAZ/A SD/ SW/";
              else expected = (first ? "LO/+" : "LO/") + " PAZ/A SD/";
              check(
                  observed.equals(expected), order + " exclusion " + observed + " vs " + expected);
              excluded++;
            }
          }
    check(
        mismatches == expectedCounts[0] && collapse == expectedCounts[1],
        "mismatch counts " + mismatches + " " + collapse);
    System.out.printf(
        "%d mixed, %d mismatches, %d entire mixed groups in solvent, %d tie controls%n",
        total, mismatches, collapse, excluded);
  }
}
