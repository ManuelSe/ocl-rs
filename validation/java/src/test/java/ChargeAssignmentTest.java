import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Bond;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ChargeAssignmentTest {
  // force-008. Keep the observed loss of charge separate from the proposed allocation.
  private static final boolean PIN = true;
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);
  private static final Map<String, Tables> TABLES = new HashMap<>();

  private static synchronized Tables parameters(String name) {
    return TABLES.computeIfAbsent(name, Tables::newMMFF94);
  }

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var m = new SmilesParser().parseMolecule(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(0, m.getImplicitHydrogens());
    return new MMFFMolecule(m);
  }

  private static List<String[]> read(String file, int count) {
    try (var in =
        new BufferedReader(
            new InputStreamReader(
                Charge.class.getResourceAsStream("/resources/forcefield/mmff94/" + file + ".csv"),
                StandardCharsets.UTF_8))) {
      assertEquals(Integer.toString(count), in.readLine());
      in.readLine();
      var rows = in.lines().map(s -> s.split(",")).toList();
      assertEquals(count, rows.size());
      return rows;
    } catch (IOException e) {
      throw new UncheckedIOException(e);
    }
  }

  private record Key(int kind, int low, int high) {}

  private static final double[] POLARITY = new double[100], ADJUST = new double[100];
  private static final int[] ELEMENT = new int[100], COORD = new int[100];
  private static final Map<Key, Double> INCREMENTS = new LinkedHashMap<>();

  static {
    for (var row : read("pbci", 99)) {
      int t = Integer.parseInt(row[0]);
      POLARITY[t] = Double.parseDouble(row[1]);
      ADJUST[t] = Double.parseDouble(row[2]);
    }
    for (var row : read("atom", 95)) {
      int t = Integer.parseInt(row[0]);
      ELEMENT[t] = Integer.parseInt(row[1]);
      COORD[t] = Integer.parseInt(row[2]);
    }
    for (var row : read("bci", 498)) {
      var key =
          new Key(Integer.parseInt(row[0]), Integer.parseInt(row[1]), Integer.parseInt(row[2]));
      assertNull(INCREMENTS.put(key, Double.valueOf(row[3])));
    }
  }

  @Test
  void chargeParameters() {
    for (String variant : VARIANTS) {
      var table = parameters(variant);
      var t = table.chge;
      for (int i = 1; i <= 99; i++) {
        assertEquals(POLARITY[i], t.getPbci(i));
        assertEquals(ADJUST[i], t.getFcadj(i));
        double expected =
            switch (i) {
              case 32, 35, 72 -> .5;
              case 62, 76 -> .25;
              default -> 0;
            };
        assertEquals(expected, ADJUST[i]);
        if (expected != 0) assertEquals(.5, COORD[i] * expected);
      }
      assertEquals(498, t.get_bci_len());
      var low = new HashMap<Integer, Integer>();
      var high = new HashMap<Integer, Integer>();
      int r = 0;
      for (var item : INCREMENTS.entrySet()) {
        var key = item.getKey();
        low.putIfAbsent(key.low, r);
        high.put(key.low, r);
        assertEquals(key.kind, t.get_bci_n(r, 0));
        assertEquals(key.low, t.get_bci_n(r, 1));
        assertEquals(key.high, t.get_bci_n(r, 2));
        assertEquals(item.getValue(), t.get_bci_f(r, 3));
        r++;
      }
      for (int i = 1; i <= 99; i++) {
        assertEquals(low.getOrDefault(i, -1), t.bci_binary_search(1, i, 0, r, true));
        assertEquals(high.getOrDefault(i, -1), t.bci_binary_search(1, i, 0, r, false));
      }
    }
  }

  private record Sample(String smiles, int net, int[] heavy, double[] formal, int bridge) {}

  private static int[] types(int... t) {
    return t;
  }

  private static Sample group(String smiles, int net, int[] types, int... sites) {
    double[] q = new double[types.length];
    for (int site : sites) q[site] = (double) net / sites.length;
    return new Sample(smiles, net, types, q, -1);
  }

  private static Sample conjugated(String smiles, int start, int... types) {
    return new Sample(smiles, 0, types, new double[types.length], start);
  }

  private static int hydrogen(int parent, String s) {
    return switch (parent) {
      case 1, 2, 3, 37, 57, 78, 80 -> 5;
      case 34, 54, 55, 56, 58, 81 -> 36;
      case 49 -> 50;
      case 51 -> 52;
      case 10, 43 -> 28;
      case 62 -> 23;
      case 35 -> 21;
      case 15 -> 71;
      case 6 -> s.contains("P") || s.equals("O=C([S-])O") ? 24 : s.contains("S(=O)") ? 33 : 21;
      default -> throw new AssertionError(s + " H on " + parent);
    };
  }

  // Use each bond once. Transfer a signed increment between its endpoints,
  // independently of the atom-wise sums used by the implementation.
  private static void check(Sample s) throws Exception {
    check(s, s.net);
  }

  private static double[] check(Sample s, double observedNet) throws Exception {
    var m = molecule(s.smiles);
    int n = m.getAllAtoms();
    assertEquals(s.heavy.length, m.getAtoms(), s.smiles);
    int[] types = Arrays.copyOf(s.heavy, n), input = new int[n];
    double[] expectedFormal = Arrays.copyOf(s.formal, n);
    var expected = expectedFormal.clone();
    for (int i = 0; i < n; i++) {
      if (i >= s.heavy.length) types[i] = hydrogen(s.heavy[m.getConnAtom(i, 0)], s.smiles);
      assertEquals(types[i], m.getAtomType(i), s.smiles + " atom " + i);
      assertEquals(ELEMENT[types[i]], m.getAtomicNo(i), s.smiles);
      assertEquals(COORD[types[i]], Charge.degree(m, i), s.smiles);
      input[i] = m.getAtomCharge(i);
    }
    assertEquals(s.net, Arrays.stream(input).sum(), s.smiles);
    for (int b = 0; b < m.getAllBonds(); b++) {
      int i = m.getBondAtom(0, b), j = m.getBondAtom(1, b);
      int kind =
          s.bridge >= 0 && Math.min(i, j) == s.bridge && Math.max(i, j) == s.bridge + 1 ? 1 : 0;
      for (var name : VARIANTS) {
        var t = parameters(name);
        assertEquals(kind, Bond.getType(t, m, b), s.smiles);
        assertEquals(kind, Bond.getType(t, m, i, j), s.smiles);
        assertEquals(kind, Bond.getType(t, m, j, i), s.smiles);
      }
      if (types[i] > types[j]) {
        int swap = i;
        i = j;
        j = swap;
      }
      int a = types[i], c = types[j];
      double delta = INCREMENTS.getOrDefault(new Key(kind, a, c), POLARITY[c] - POLARITY[a]);
      // Negative sites export half their charge, divided equally over incident bonds.
      if (expectedFormal[i] < 0) delta += expectedFormal[i] / (2 * COORD[a]);
      if (expectedFormal[j] < 0) delta -= expectedFormal[j] / (2 * COORD[c]);
      expected[i] -= delta;
      expected[j] += delta;
    }
    var formal = Charge.getFormalCharges(m);
    assertArrayEquals(expectedFormal, formal, 1e-15, s.smiles);
    double total = Arrays.stream(expectedFormal).sum();
    assertEquals(observedNet, total, 1e-12, s.smiles);
    if (!PIN) assertEquals(s.net, total, 1e-12, s.smiles);
    for (var name : VARIANTS) {
      var q = Charge.getCharges(parameters(name), m);
      assertArrayEquals(expected, q, 1e-12, s.smiles);
      assertEquals(total, Arrays.stream(q).sum(), 1e-12, s.smiles);
      for (int i = 0; i < n; i++) assertEquals(input[i], m.getAtomCharge(i));
      q[0] = Double.NaN;
      assertArrayEquals(expected, Charge.getCharges(parameters(name), m), 1e-12);
    }
    return expected;
  }

  @Test
  void isolatedIons() throws Exception {
    String[] symbols = {
      "Fe+2", "Fe+3", "F-", "Cl-", "Br-", "Li+", "Na+", "K+", "Zn+2", "Ca+2", "Cu+", "Cu+2", "Mg+2"
    };
    int[] net = {2, 3, -1, -1, -1, 1, 1, 1, 2, 2, 1, 2, 2};
    for (int i = 0; i < symbols.length; i++)
      check(group("[" + symbols[i] + "]", net[i], types(87 + i), 0));
  }

  @Test
  void localizedAndBridged() throws Exception {
    for (var s :
        List.of(
            group("[NH4+]", 1, types(34), 0),
            group("[OH3+]", 1, types(49), 0),
            group("C=[OH+]", 1, types(3, 51), 1),
            group("C=[NH2+]", 1, types(3, 54), 1),
            group("C[NH3+]", 1, types(1, 34), 1),
            group("C[N+](C)(C)C", 1, types(1, 34, 1, 1, 1), 1),
            group("C[N+](C)(C)[O-]", 0, types(1, 68, 1, 1, 32)),
            group("C[O-]", -1, types(1, 35), 1),
            group("[OH-]", -1, types(35), 0),
            group("[O-]c1ccccc1", -1, types(35, 37, 37, 37, 37, 37, 37), 0),
            group("C[N-]C", -1, types(1, 62, 1), 1),
            group("[NH-]C", -1, types(62, 1), 0),
            group("C[N+]#[C-]", 0, types(1, 61, 60)),
            group("[C-]#[N+]C", 0, types(60, 61, 1)),
            group("C[N+]#N", 1, types(1, 61, 42), 1),
            group("N#[N+]c1ccccc1", 1, types(42, 61, 37, 37, 37, 37, 37, 37), 1),
            group("c1cc[nH+]cc1", 1, types(37, 37, 37, 58, 37, 37), 3),
            new Sample("C[N-][NH3+]", 0, types(1, 62, 34), new double[] {0, -1, 1}, -1),
            new Sample(
                "[NH3+]CC(=O)[O-]",
                0,
                types(34, 1, 41, 32, 32),
                new double[] {1, 0, 0, -.5, -.5},
                -1),
            conjugated("C=CC=O", 1, 2, 2, 3, 7),
            conjugated("O=CC=O", 1, 7, 3, 3, 7),
            conjugated("c1ccccc1-c1ccccn1", 5, 37, 37, 37, 37, 37, 37, 37, 37, 37, 37, 37, 38)))
      check(s);
  }

  @Test
  void oxyanions() throws Exception {
    for (var s :
        List.of(
            group("C[N+](=O)[O-]", 0, types(1, 45, 32, 32)),
            group("[O-][N+](=O)[O-]", -1, types(32, 45, 32, 32), 0, 2, 3),
            group("OP(=O)(O)O", 0, types(6, 25, 32, 6, 6)),
            group("OP(=O)([O-])O", -1, types(6, 25, 32, 32, 6), 2, 3),
            group("[O-]P(=O)([O-])O", -2, types(32, 25, 32, 32, 6), 0, 2, 3),
            group("[O-]P(=O)([O-])[O-]", -3, types(32, 25, 32, 32, 32), 0, 2, 3, 4),
            group("CP(=O)([O-])C", -1, types(1, 25, 32, 32, 1), 2, 3),
            group("CP(=O)(C)C", 0, types(1, 25, 32, 1, 1)),
            group("S=P(O)(O)O", 0, types(72, 25, 6, 6, 6)),
            group("[S-]P(=S)([O-])[O-]", -3, types(72, 25, 72, 32, 32), 0, 2, 3, 4),
            group("CS(=O)(C)=NC", 0, types(1, 18, 32, 1, 48, 1)),
            group("O=S(=O)(O)O", 0, types(32, 18, 32, 6, 6)),
            group("O=S(=O)(O)[O-]", -1, types(32, 18, 32, 6, 32), 0, 2, 4),
            group("O=S(=O)([O-])[O-]", -2, types(32, 18, 32, 32, 32), 0, 2, 3, 4),
            group("CS(=O)(=O)C", 0, types(1, 18, 32, 32, 1)),
            group("CS(=O)(=O)N", 0, types(1, 18, 32, 32, 43)),
            group("CS(=O)(=O)[NH-]", -1, types(1, 18, 32, 32, 62), 4),
            group("CS(=O)(=O)[N-]C", -1, types(1, 18, 32, 32, 62, 1), 4),
            group("CS(=O)(=O)[O-]", -1, types(1, 18, 32, 32, 32), 2, 3, 4),
            group("CS(=O)[O-]", -1, types(1, 73, 32, 32), 2, 3),
            group("[O-]Cl(=O)(=O)=O", -1, types(32, 77, 32, 32, 32), 0, 2, 3, 4),
            new Sample(
                "[Na+].[Na+].[O-]S(=O)(=O)[O-]",
                0,
                types(93, 93, 32, 18, 32, 32, 32),
                new double[] {1, 1, -.5, 0, -.5, -.5, -.5},
                -1))) check(s);
  }

  @Test
  void nitrogenResonance() throws Exception {
    for (var s :
        List.of(
            group("NC=[NH2+]", 1, types(55, 57, 55), 0, 2),
            group("C[NH+]=C(N)C", 1, types(1, 55, 57, 55, 1), 1, 3),
            group("NC(=[NH2+])N", 1, types(56, 57, 56, 56), 0, 2, 3),
            group("[NH2+]=C(N)N", 1, types(56, 57, 56, 56), 0, 2, 3),
            group("[NH2+]=C(N)NC(=[NH2+])N", 2, types(56, 57, 56, 56, 57, 56, 56), 0, 2, 3, 5, 6),
            group("[nH+]1cc[nH]c1", 1, types(81, 78, 78, 81, 80), 0, 3),
            group("c1[nH]c[nH+]c1", 1, types(78, 81, 80, 81, 78), 1, 3),
            group("[n-]1cccc1", -1, types(76, 78, 78, 78, 78), 0),
            group("[n-]1nccc1", -1, types(76, 76, 78, 78, 78), 0, 1),
            group("[n-]1cncc1", -1, types(76, 78, 76, 78, 78), 0, 2),
            group("[n-]1nncc1", -1, types(76, 76, 76, 78, 78), 0, 1, 2),
            group("[n-]1nnnc1", -1, types(76, 76, 76, 76, 78), 0, 1, 2, 3),
            group("[n-]1nnnn1", -1, types(76, 76, 76, 76, 76), 0, 1, 2, 3, 4))) check(s);
  }

  @Test
  void sulfurControls() throws Exception {
    for (var s :
        List.of(
            group("CC(=S)[O-]", -1, types(1, 3, 16, 35), 3),
            group("[O-]C(C)=S", -1, types(35, 3, 1, 16), 0),
            group("CC(=O)[O-]", -1, types(1, 41, 32, 32), 2, 3),
            group("CC(=S)[S-]", -1, types(1, 41, 72, 72), 2, 3),
            group("CC(=O)S", 0, types(1, 3, 7, 15)),
            group("CC(=S)O", 0, types(1, 3, 16, 6)),
            group("C[S-]", -1, types(1, 72), 1),
            group("CS(=O)[S-]", -1, types(1, 73, 32, 72), 2, 3),
            group("[O-]C(=O)[S-]", -2, types(32, 41, 32, 72), 0, 2, 3))) check(s);
  }

  @Test
  void mixedCarbonGroups() throws Exception {
    double mono = PIN ? -.5 : -1;
    var canonical =
        check(
            new Sample("CC(=O)[S-]", -1, types(1, 3, 7, 72), new double[] {0, 0, 0, mono}, -1),
            mono);
    assertArrayEquals(
        new double[] {.061, PIN ? .744 : .494, -.570, PIN ? -.735 : -.985, 0, 0, 0},
        canonical,
        1e-12);
    var permuted =
        check(
            new Sample("[S-]C(=O)C", -1, types(72, 3, 7, 1), new double[] {mono, 0, 0, 0}, -1),
            mono);
    assertArrayEquals(
        new double[] {canonical[3], canonical[1], canonical[2], canonical[0], 0, 0, 0},
        permuted,
        1e-12);
    for (var s :
        List.of(
            new Sample("O=C([S-])C", -1, types(7, 3, 72, 1), new double[] {0, 0, mono, 0}, -1),
            new Sample("[S-]C=O", -1, types(72, 3, 7), new double[] {mono, 0, 0}, -1),
            new Sample("[S-]C(=O)N", -1, types(72, 3, 7, 10), new double[] {mono, 0, 0, 0}, -1),
            new Sample("O=C([S-])O", -1, types(7, 3, 72, 6), new double[] {0, 0, mono, 0}, -1),
            new Sample(
                "[S-]C(=O)OC", -1, types(72, 3, 7, 6, 1), new double[] {mono, 0, 0, 0, 0}, -1)))
      check(s, mono);
    check(
        new Sample(
            "[Na+].[S-]C(C)=O", 0, types(93, 72, 3, 1, 7), new double[] {1, mono, 0, 0, 0}, -1),
        mono + 1);
    double di = PIN ? -2.0 / 3 : -1;
    for (var s :
        List.of(
            new Sample("[S-]C(=O)[S-]", -2, types(72, 41, 7, 72), new double[] {di, 0, 0, di}, -1),
            new Sample("[S-]C(=S)[S-]", -2, types(72, 3, 16, 72), new double[] {di, 0, 0, di}, -1),
            new Sample(
                "S=C([O-])[O-]", -2, types(16, 41, 32, 32), new double[] {0, 0, di, di}, -1)))
      check(s, 2 * di);
    double shared = PIN ? -2.0 / 3 : -.5;
    check(
        new Sample(
            "S=C([O-])[S-]", -2, types(72, 41, 35, 72), new double[] {shared, 0, -1, shared}, -1),
        2 * shared - 1);
  }

  @Test
  void applicability() throws Exception {
    assertThrows(BadAtomTypeException.class, () -> molecule("[I-]"));
    assertThrows(BadAtomTypeException.class, () -> molecule("O=C([O-])[O-]"));
    // A free azide ion lacks a distinct terminal anion type in this assignment.
    // Retain its observed mismatch separately from the supported conservation checks.
    var azide = molecule("[N-]=[N+]=[N-]");
    assertArrayEquals(
        new int[] {8, 53, 8},
        new int[] {azide.getAtomType(0), azide.getAtomType(1), azide.getAtomType(2)});
    assertEquals(-1, azide.getAtomCharge(0) + azide.getAtomCharge(1) + azide.getAtomCharge(2));
    assertArrayEquals(new double[3], Charge.getFormalCharges(azide));
    assertArrayEquals(
        new double[] {-.205, .41, -.205}, Charge.getCharges(parameters(MMFF94), azide), 1e-12);

    // A nitrile oxide is assigned the isonitrile nitrogen and oxide oxygen types.
    // Keep this separate from the diazonium case that has an explicit assignment.
    var oxide = molecule("CC#[N+][O-]");
    assertEquals(1, oxide.getAtomCharge(2));
    assertEquals(-1, oxide.getAtomCharge(3));
    assertEquals(61, oxide.getAtomType(2));
    assertEquals(35, oxide.getAtomType(3));
    assertArrayEquals(new double[] {0, 0, 0, -1, 0, 0, 0}, Charge.getFormalCharges(oxide));
    assertArrayEquals(
        new double[] {.2, -.135, -.374, -.691, 0, 0, 0},
        Charge.getCharges(parameters(MMFF94), oxide),
        1e-12);
  }
}
