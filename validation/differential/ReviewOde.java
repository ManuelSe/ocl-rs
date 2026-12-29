import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.io.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

public class ReviewOde {
  record Entry(String smiles, String code, String xy, String fp, long[] bits) {
    static Entry of(String s) {
      var parser = new SmilesParser();
      parser.setRandomSeed(457);
      var m = parser.parseMolecule(s);
      m.ensureHelperArrays(cHelperCIP);
      var canon = new Canonizer(m);
      var handler = DescriptorHandlerFFP512.getDefaultInstance();
      return new Entry(
          s,
          canon.getIDCode(),
          canon.getEncodedCoordinates(),
          handler.encode(handler.createDescriptor(m)),
          DescriptorHandlerLongFFP512.getDefaultInstance().createDescriptor(m));
    }
  }

  record Row(String lot, Entry sample, Entry reference, boolean children, String note) {}

  static final Entry S = Entry.of("C[C@H](O)C(=O)[O-]"),
      R = Entry.of("C[C@@H](O)C(=O)[O-]"),
      N = Entry.of("CC#N"),
      E = Entry.of("[13CH3]OC"),
      X = Entry.of("CCl"),
      Y = Entry.of("CCBr");
  static final List<Row> rows =
      List.of(
          new Row("A", S, X, true, "start"),
          new Row("B", N, Y, true, "next"),
          new Row("C", null, X, true, "blank"),
          new Row("D", R, Y, false, ""),
          new Row("E", E, null, true, "label"),
          new Row("F", null, null, false, ""),
          new Row("G", S, Y, true, "last"));

  static void put(DWARFileCreator w, int id, int xy, int fp, Entry e, boolean children) {
    if (e == null) return;
    w.setRowStructure(e.code(), id);
    if (children) {
      w.setRowCoordinates(e.xy(), xy);
      w.setRowValue(e.fp(), fp);
    }
  }

  static String table(boolean pair, boolean exchange, boolean reverse, boolean shortRows)
      throws Exception {
    var text = new StringWriter();
    var w = new DWARFileCreator(new BufferedWriter(text));
    int lot = w.addAlphanumericalColumn("Lot");
    int a = w.addStructureColumn(exchange ? "Reference" : "Sample", "Lot");
    int b = pair ? w.addStructureColumn(exchange ? "Sample" : "Reference", null) : -1;
    int bx = pair ? w.add2DCoordinatesColumn(b) : -1;
    int bf = pair ? w.addDescriptorColumn("FragFp", DescriptorHandlerFFP512.VERSION, b) : -1;
    int ax = w.add2DCoordinatesColumn(a);
    int af = w.addDescriptorColumn("FragFp", DescriptorHandlerFFP512.VERSION, a);
    int note = w.addAlphanumericalColumn("Comment");
    w.writeHeader(rows.size());
    for (var row : rows) {
      w.setRowValue(row.lot(), lot);
      put(w, a, ax, af, exchange ? row.reference() : row.sample(), row.children());
      if (pair) put(w, b, bx, bf, exchange ? row.sample() : row.reference(), row.children());
      w.setRowValue(row.note(), note);
      w.writeCurrentRow();
    }
    w.writeEnd();
    String body = text.toString();
    if (reverse) {
      int begin = body.indexOf("<columnName="), end = body.indexOf("</column properties>");
      var parts = Arrays.asList(body.substring(begin, end).split("(?=<columnName=)"));
      Collections.reverse(parts);
      body = body.substring(0, begin) + String.join("", parts) + body.substring(end);
    }
    return shortRows ? body.replaceAll("(?m)\\t+$", "") : body;
  }

  static final class Headless extends CompoundFileHelper {
    public String selectOption(String message, String title, String[] options) {
      if (!List.of(options).contains("Lot")) throw new AssertionError("missing Lot");
      return "Lot";
    }

    public File selectFileToOpen(String title, int types) {
      throw new AssertionError();
    }

    public String selectFileToSave(String title, int type, String suggestion) {
      throw new AssertionError();
    }

    public void showMessage(String message) {
      throw new AssertionError(message);
    }
  }

  static boolean structure(StereoMolecule m, Entry e) {
    if (m == null || e == null) return m == null && e == null;
    m.ensureHelperArrays(cHelperCIP);
    var atoms = new ArrayList<String>();
    var orders = new ArrayList<Integer>();
    int parity = 0;
    for (int i = 0; i < m.getAllAtoms(); i++) {
      atoms.add(m.getAtomLabel(i) + m.getAtomMass(i) + ":" + m.getAtomCharge(i));
      if (m.getAtomCIPParity(i) != 0) {
        if (parity != 0) return false;
        parity = m.getAtomCIPParity(i);
      }
    }
    for (int b = 0; b < m.getAllBonds(); b++) orders.add(m.getBondOrder(b));
    Collections.sort(atoms);
    Collections.sort(orders);
    if (!e.code().equals(m.getIDCode())) return false;
    if (e == S || e == R)
      return parity == (e == S ? cAtomCIPParitySorP : cAtomCIPParityRorM)
          && atoms.equals(List.of("C0:0", "C0:0", "C0:0", "O0:-1", "O0:0", "O0:0"))
          && orders.equals(List.of(1, 1, 1, 1, 2));
    if (parity != 0) return false;
    if (e == N)
      return atoms.equals(List.of("C0:0", "C0:0", "N0:0")) && orders.equals(List.of(1, 3));
    if (e == E)
      return atoms.equals(List.of("C0:0", "C13:0", "O0:0")) && orders.equals(List.of(1, 1));
    if (e == X) return atoms.equals(List.of("C0:0", "Cl0:0")) && orders.equals(List.of(1));
    return e == Y && atoms.equals(List.of("Br0:0", "C0:0", "C0:0")) && orders.equals(List.of(1, 1));
  }

  static void check(List<String> errors, boolean ok, String what) {
    if (!ok) errors.add(what);
  }

  static String direct(File f, boolean exchange, int mode) {
    var errors = new ArrayList<String>();
    var parser = new ODEFileParser(f);
    parser.setDescriptorHandlerFactory(DescriptorHandlerStandard2DFactory.getFactory());
    check(errors, Arrays.equals(parser.getFieldNames(), new String[] {"Lot", "Comment"}), "fields");
    for (int i = 0; i < rows.size(); i++) {
      Row row = rows.get(i);
      String key = row.lot();
      Entry e = exchange ? row.reference() : row.sample();
      boolean next =
          mode == 0 || mode == 2 && i % 2 == 0 ? parser.next() : parser.moreRecordsAvailable();
      if (!next) throw new AssertionError("ended " + key);
      check(errors, key.equals(parser.getFieldData(parser.getFieldIndex("Lot"))), key + "-lot");
      check(
          errors,
          row.note().equals(parser.getFieldData(parser.getFieldIndex("Comment"))),
          key + "-note");
      check(errors, Objects.equals(parser.getIDCode(), e == null ? null : e.code()), key + "-id");
      check(
          errors,
          Objects.equals(parser.getCoordinates(), e == null || !row.children() ? null : e.xy()),
          key + "-xy");
      check(
          errors,
          Objects.equals(parser.getIndex(), e == null || !row.children() ? null : e.fp()),
          key + "-stored");
      var m = parser.getMolecule();
      check(errors, structure(m, e), key + "-mol");
      if (e != null && m != null)
        check(
            errors,
            Arrays.equals((long[]) parser.getDescriptor("FragFp"), e.bits()),
            key + "-computed");
    }
    check(errors, !parser.next(), "end");
    return String.join(",", errors);
  }

  static String helper(File f, boolean exchange) {
    var errors = new ArrayList<String>();
    var helper = new Headless();
    var valid = rows.stream().filter(r -> (exchange ? r.reference() : r.sample()) != null).toList();
    int absent = rows.size() - valid.size();
    var ids = helper.readIDCodesFromFile(f);
    check(
        errors,
        helper.getRecordCount() == rows.size()
            && helper.getErrorCount() == absent
            && ids.size() == valid.size(),
        "id-count");
    var labels = helper.readIDCodesWithNamesFromFile(f, true);
    check(
        errors,
        helper.getRecordCount() == rows.size()
            && helper.getErrorCount() == absent
            && labels.size() == valid.size(),
        "xy-count");
    var structures = helper.readStructuresFromFile(f, true);
    check(
        errors,
        helper.getRecordCount() == rows.size()
            && helper.getErrorCount() == absent
            && structures.size() == valid.size(),
        "mol-count");
    var observed = structures.stream().map(StereoMolecule::getName).toList();
    var wanted = valid.stream().map(Row::lot).toList();
    check(errors, wanted.equals(observed), "lots-" + String.join("", observed));
    for (int i = 0; i < valid.size(); i++) {
      var row = valid.get(i);
      var key = row.lot();
      var e = exchange ? row.reference() : row.sample();
      check(errors, i < ids.size() && e.code().equals(ids.get(i)), key + "-id");
      String xy = e.code() + (row.children() ? " " + e.xy() : "");
      check(
          errors,
          i < labels.size() && xy.equals(labels.get(i)[0]) && key.equals(labels.get(i)[1]),
          key + "-xy");
      check(
          errors,
          i < structures.size()
              && structure(structures.get(i), e)
              && key.equals(structures.get(i).getName()),
          key + "-mol");
    }
    return String.join(",", errors);
  }

  public static void main(String[] args) throws Exception {
    if (S.code().equals(R.code()) || Arrays.equals(S.bits(), N.bits()) || X.fp().equals(Y.fp()))
      throw new AssertionError("indistinguishable controls");
    int bad = 0;
    var folder = Files.createTempDirectory("ode-audit-");
    try {
      System.out.println("case\treader\tmismatches");
      for (boolean pair : List.of(false, true))
        for (boolean exchange : List.of(false, true))
          for (boolean reverse : List.of(false, true))
            for (boolean shortRows : List.of(false, true)) {
              if (!pair && (exchange || reverse)) continue;
              String name =
                  (pair ? exchange ? "reference" : "sample" : "single")
                      + (reverse ? "-reverse" : "")
                      + (shortRows ? "-short" : "-full");
              Path path = folder.resolve(name + ".ode");
              try {
                Files.writeString(path, table(pair, exchange, reverse, shortRows));
                for (int i = 0; i < 4; i++) {
                  String errors;
                  try {
                    errors =
                        i == 3
                            ? helper(path.toFile(), exchange)
                            : direct(path.toFile(), exchange, i);
                  } catch (RuntimeException | AssertionError failure) {
                    errors = failure.getClass().getSimpleName();
                  }
                  if (!errors.isEmpty()) bad++;
                  System.out.println(
                      name
                          + "\t"
                          + List.of("next", "legacy", "mixed", "helper").get(i)
                          + "\t"
                          + errors);
                }
              } finally {
                Files.deleteIfExists(path);
              }
            }
    } finally {
      Files.delete(folder);
    }
    if (bad != 0) throw new AssertionError(bad + " failing file/reader pairs");
  }
}
