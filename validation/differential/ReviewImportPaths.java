import static java.nio.charset.StandardCharsets.UTF_8;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;

public class ReviewImportPaths {
  static final String HEADER = "$RDFILE 1\n$DATM 12/29/26 12:00\n";
  static int bad, total;

  interface Probe {
    void run() throws Exception;
  }

  static void test(String name, Probe action) {
    total++;
    try {
      action.run();
      System.err.println(name + " PASS");
    } catch (Exception | AssertionError e) {
      bad++;
      System.err.println(
          name
              + " FAIL "
              + e.getClass().getSimpleName()
              + (e instanceof AssertionError ? " " + e.getMessage() : ""));
    }
  }

  static void check(boolean b, String message) {
    if (!b) throw new AssertionError(message);
  }

  static void drawing(String path, int element) {
    var mol = CDXParser.parseFile(path);
    check(mol != null, "absent");
    mol.ensureHelperArrays(Molecule.cHelperNeighbours);
    check(mol.getAllAtoms() == 19 && mol.getAllBonds() == 18, "chain size");
    int last = -1;
    for (int a = 0; a < 19; a++) {
      if (mol.getAtomicNo(a) != 6) {
        check(last == -1, "heteroatom count");
        last = a;
      }
      check(mol.getAtomCharge(a) == 0, "formal charge");
    }
    check(
        last != -1 && mol.getAtomicNo(last) == element,
        "terminal element " + (last < 0 ? "missing" : mol.getAtomicNo(last)));
    check(mol.getImplicitHydrogens(last) == 9 - element, "terminal H");
    int previous = -1;
    for (int i = 0; i < 19; i++) {
      check(mol.getConnAtoms(last) == (i == 0 || i == 18 ? 1 : 2), "degree");
      if (i == 18) break;
      int k = mol.getConnAtom(last, 0) == previous ? 1 : 0;
      check(mol.getConnBondOrder(last, k) == 1, "bond order");
      int next = mol.getConnAtom(last, k);
      previous = last;
      last = next;
    }
  }

  static void paths(Path dir, byte[] alcohol, byte[] amine) throws Exception {
    var prefix = Files.write(dir.resolve("lot.cdxml"), alcohol);
    var hash = Files.write(dir.resolve("lot.cdxml#2.cdxml"), amine);
    var spaced = Files.write(dir.resolve("lot 2.cdxml"), alcohol);
    var percent = Files.write(dir.resolve("lot%202.cdxml"), amine);
    test("ordinary", () -> drawing(prefix.toString(), 8));
    test("space", () -> drawing(spaced.toString(), 8));
    test("literal-hash", () -> drawing(hash.toString(), 7));
    test("literal-percent", () -> drawing(percent.toString(), 7));
    test("escaped-hash", () -> drawing(hash.toUri().toASCIIString(), 7));
    test("escaped-percent", () -> drawing(percent.toUri().toASCIIString(), 7));
    test("url-fragment", () -> drawing(prefix.toUri().toASCIIString() + "#2.cdxml", 8));
    test("url-space", () -> drawing(spaced.toUri().toASCIIString(), 8));
    System.err.println(
        "single-slash file URI available "
            + (ParserUtils.getURLContentsAsBytes(prefix.toFile().toURI().toASCIIString()) != null));
    Files.delete(hash);
    test(
        "absent",
        () ->
            check(
                ParserUtils.getURLContentsAsBytes(hash.toString()) == null, "substituted prefix"));
    var data = dir.resolve("pair.bin");
    try (var out = Files.newOutputStream(data)) {
      out.write(amine);
      out.write(alcohol);
    }
    check(amine.length > 1024 && amine.length % 1024 != 0, "need non-aligned long first drawing");
    for (boolean output : List.of(true, false)) {
      for (boolean exact : List.of(true, false)) {
        test(
            "stream-" + (output ? "output" : "array") + "-" + (exact ? "boundary" : "eof"),
            () -> {
              try (var in = new FileInputStream(data.toFile())) {
                var out = output ? new ByteArrayOutputStream() : null;
                var result =
                    ParserUtils.getLimitedStreamBytes(
                        in, exact ? amine.length : -1, out, false, false);
                if (output) check(result == null, "output result");
                var bytes = output ? out.toByteArray() : result;
                var rest = in.readAllBytes();
                check(
                    Arrays.equals(exact ? amine : Files.readAllBytes(data), bytes)
                        && Arrays.equals(exact ? alcohol : new byte[0], rest),
                    "wrote " + bytes.length + " left " + rest.length);
              }
            });
      }
    }
  }

  static StereoMolecule molecule(int n, boolean product) {
    var p = new SmilesParser();
    p.setRandomSeed(605);
    return p.parseMolecule("C".repeat(n) + (product ? "=O" : "O"));
  }

  static String record(boolean reaction, boolean v3, int n, String reg) {
    String text;
    if (reaction) {
      var r = new Reaction("alcohol");
      r.addReactant(molecule(n, false));
      r.addProduct(molecule(n, true));
      text = v3 ? new RXNFileV3Creator(r).getRXNfile() : new RXNFileCreator(r).getRXNfile();
    } else {
      var m = molecule(n, false);
      text = v3 ? new MolfileV3Creator(m).getMolfile() : new MolfileCreator(m).getMolfile();
    }
    return (reaction ? "$RFMT" : "$MFMT")
        + reg
        + "\n"
        + text.stripTrailing()
        + "\n$DTYPE Sample\n$DATUM lot-"
        + n
        + "\n";
  }

  static void chain(StereoMolecule m, int n, boolean product) {
    check(m != null && m.getAllAtoms() == n + 1 && m.getAllBonds() == n, "size");
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int oxygen = 0;
    for (int i = 0; i <= n; i++) {
      check(m.getAtomCharge(i) == 0, "charge");
      if (m.getAtomicNo(i) == 8) {
        oxygen++;
        check(m.getConnAtoms(i) == 1 && m.getConnBondOrder(i, 0) == (product ? 2 : 1), "C-O order");
      } else check(m.getAtomicNo(i) == 6, "skeleton");
    }
    check(oxygen == 1 && m.getFragments().length == 1, "oxygen");
  }

  static void consume(RDFileParser p, boolean rx, int n) {
    check(p.hasNext() && p.isReactionNext() == rx && p.isMoleculeNext() != rx, "lookahead");
    if (rx) {
      var reaction = p.getNextReaction();
      check(
          reaction != null && reaction.getReactants() == 1 && reaction.getProducts() == 1,
          "reaction");
      chain(reaction.getReactant(0), n, false);
      chain(reaction.getProduct(0), n, true);
    } else chain(p.getNextMolecule(), n, false);
    check(("lot-" + n).equals(p.getFieldData("Sample")), "sample " + p.getFieldData("Sample"));
  }

  static BufferedReader stream(Path f) throws IOException {
    return new BufferedReader(new InputStreamReader(Files.newInputStream(f), UTF_8), 5);
  }

  static void records(Path dir) throws Exception {
    for (boolean rx : List.of(true, false))
      for (boolean v3 : List.of(true, false)) {
        var prefix = (rx ? "reaction" : "molecule") + (v3 ? "-v3" : "-v2");
        var id = rx ? "$R" : "$M";
        String single = record(rx, v3, 1, ""), numbered = record(rx, v3, 1, " " + id + "IREG 001");
        String second = record(rx, v3, 2, " " + id + "EREG sample-B");
        String ref =
            id + "EREG previous\n$DTYPE Sample\n$DATUM reference\n$DTYPE Ref\n$DATUM only\n";
        String field =
            "$DTYPE Result\n$DATUM one\nsecond\n$DTYPE Long\n$DATUM " + "C".repeat(73) + "+\nO\n";
        var file = dir.resolve(prefix + ".rdf");
        test(
            prefix + "-bare",
            () -> {
              Files.writeString(file, HEADER + single);
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                consume(p, rx, 1);
                check(!p.hasNext() && p.getIRegNo() == null && p.getERegNo() == null, "end");
              }
            });
        test(
            prefix + "-datum",
            () -> {
              Files.writeString(file, HEADER + numbered + field);
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                consume(p, rx, 1);
                check(
                    "one\nsecond".equals(p.getFieldData("Result"))
                        && ("C".repeat(73) + "O").equals(p.getFieldData("Long")),
                    "continued text");
                check(!p.hasNext() && p.getRowCount() == 1, "count");
              }
            });
        test(
            prefix + "-internal-scan",
            () -> {
              Files.writeString(file, HEADER + id + "IREG 8\n$DTYPE Ref\n$DATUM old\n" + second);
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                check(
                    Set.of(p.getFieldNames()).equals(Set.of("Ref", "Sample"))
                        && p.getRowCount() == 2
                        && !p.hasNext(),
                    "scan");
              }
            });
        test(
            prefix + "-embedded",
            () -> {
              Files.writeString(file, (HEADER + numbered + field + second).replace("\n", "\r\n"));
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                consume(p, rx, 1);
                check("001".equals(p.getIRegNo()) && p.getERegNo() == null, "first ID");
                check(
                    "one\nsecond".equals(p.getFieldData("Result"))
                        && ("C".repeat(73) + "O").equals(p.getFieldData("Long")),
                    "continued text");
                check(p.getRowCount() == -1, "partial");
                consume(p, rx, 2);
                check(p.getIRegNo() == null && "sample-B".equals(p.getERegNo()), "second ID");
                check(p.getFieldData().size() == 1 && !p.hasNext() && p.getRowCount() == 2, "end");
              }
            });
        var data = HEADER + numbered + ref + second + "$DTYPE Final\n$DATUM end\n";
        test(
            prefix + "-reference",
            () -> {
              Files.writeString(file, data);
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                consume(p, rx, 1);
                check(p.isReactionNext() == rx && p.isMoleculeNext() != rx, "reference lookahead");
                check(
                    (rx ? p.getNextReaction() : p.getNextMolecule()) == null,
                    "unexpected embedded entry");
                check(
                    "previous".equals(p.getERegNo())
                        && "reference".equals(p.getFieldData("Sample")),
                    "registry");
                consume(p, rx, 2);
                check(!p.hasNext() && p.getRowCount() == 3, "end");
              }
            });
        test(
            prefix + "-schema",
            () -> {
              Files.writeString(file, data);
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                var keys = Set.of(p.getFieldNames());
                check(keys.equals(Set.of("Sample", "Ref", "Final")), "keys");
                check(p.getRowCount() == 3 && !p.hasNext(), "schema count " + p.getRowCount());
              }
            });
        test(
            prefix + "-mixed",
            () -> {
              Files.writeString(
                  file,
                  HEADER + numbered + record(!rx, !v3, 2, !rx ? " $RIREG 002" : " $MIREG 002"));
              try (var in = stream(file)) {
                var p = new RDFileParser(in);
                consume(p, rx, 1);
                consume(p, !rx, 2);
                check(!p.hasNext() && p.getRowCount() == 2, "end");
              }
            });
      }
    var gzip = new ByteArrayOutputStream();
    try (var out = new GZIPOutputStream(gzip)) {
      out.write((HEADER + record(true, false, 1, "")).getBytes(UTF_8));
    }
    for (boolean intact : List.of(true, false))
      test(
          intact ? "gzip-ok" : "gzip-partial",
          () -> {
            var bytes = gzip.toByteArray();
            try (var in =
                new InputStreamReader(
                    new GZIPInputStream(
                        new ByteArrayInputStream(bytes, 0, intact ? bytes.length : 11)),
                    UTF_8)) {
              var p = new RDFileParser(in);
              if (intact) consume(p, true, 1);
              else {
                if (p.hasNext()) {
                  p.getNextReaction();
                  throw new AssertionError("record advertised");
                }
                check(
                    p.getNextReaction() == null && p.getNextMolecule() == null,
                    "unexpected record");
              }
            }
          });
  }

  public static void main(String[] args) throws Exception {
    var dir = Files.createTempDirectory("record-review-");
    try {
      paths(dir, Files.readAllBytes(Path.of(args[0])), Files.readAllBytes(Path.of(args[1])));
      records(dir);
    } finally {
      try (var files = Files.list(dir)) {
        for (var file : files.toList()) Files.delete(file);
      }
      Files.delete(dir);
    }
    if (bad > 0) throw new AssertionError(bad + "/" + total + " failures");
  }
}
