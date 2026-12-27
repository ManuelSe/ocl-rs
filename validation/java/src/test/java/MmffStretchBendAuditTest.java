import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Angle;
import com.actelion.research.chem.forcefield.mmff.type.Bond;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffStretchBendAuditTest {
  private static final List<String> VARIANTS = List.of(MMFF94, MMFF94S, MMFF94SPLUS);

  // RDKit 2026.03.4 MMFF94 and MMFF94s. Each tuple gives the zero-based
  // stbn.csv data row, then i,j,k with the first coefficient attached to i.
  // Cyclopropane row 169 is the all-zero term, omitted by RDKit.
  private static final String CASES =
      """
      C 24,1,0,2
      C1=CCC1 159,6,2,1 164,3,2,1 171,4,0,3 172,4,0,1 173,3,0,1
      C1CC1 167,3,0,4 168,3,0,1 169,1,0,2
      C1CCC1 154,4,0,5 158,4,0,1 163,1,0,3
      C=C 56,1,0,2 63,2,0,3
      C=C(C)C=C 50,2,1,3
      C=C(C)C=O 51,2,1,3
      C=C(C)c1ccccc1 53,2,1,3
      C=CC(=O)N 80,1,2,4
      C=CC(=O)O 77,1,2,4
      C=CC(=O)[O-] 61,0,1,2 67,7,1,2 209,1,2,3
      C=CC=C 54,2,1,0 57,2,1,6
      C=CC=N 55,0,1,2 62,2,1,6 76,1,2,7 79,1,2,3
      C=CC=O 78,1,2,3
      C=CCC=C 16,1,2,3
      C=CCC=O 17,1,2,3
      C=CCN 18,1,2,7 20,1,2,3 49,2,1,0 52,2,1,6
      C=CCO 19,1,2,3
      C=CN 60,0,1,2 66,5,1,2 204,1,2,6 206,6,2,7
      C=CO 58,0,1,2 64,5,1,2 107,1,2,6
      C=COC=O 106,1,2,3
      C=Cc1ccccc1 59,0,1,2 65,10,1,2 178,1,2,3
      C=N 84,2,0,3 87,2,0,1 125,0,1,4
      C=NC 27,5,2,1 124,2,1,0
      C=O 86,2,0,1
      C=[NH2+] 90,2,0,1 219,0,1,4 220,4,1,5
      CC(=O)C=C 69,0,1,3
      CC(=O)C=O 70,0,1,3
      CC(=O)O 72,0,1,3 109,1,3,7
      CC(=O)[O-] 39,4,0,1 208,0,1,2
      CC(=O)c1ccccc1 75,0,1,3 96,2,1,3 179,1,3,4
      CC(C)=C 48,0,1,2
      CC(C)=O 68,0,1,2
      CC(N)=O 74,0,1,2
      CC1CC1 34,4,0,1 165,0,1,7 166,0,1,2
      CC1CCC1 33,5,0,1 150,0,1,8 151,0,1,2
      CC=O 21,1,0,3 71,0,1,6 73,0,1,2
      CCC 0,0,1,2 3,1,0,3
      CCC(=O)[O-] 13,0,1,2
      CCC=C 1,0,1,2
      CCC=O 2,0,1,2
      CCCl 8,0,1,2
      CCF 7,0,1,2
      CCN 5,0,1,2 26,6,1,2 119,1,2,8
      CCNC(N)=[NH2+] 14,0,1,2
      CCNC=O 6,0,1,2 28,8,1,2 127,1,2,3 129,1,2,10
      CCO 4,0,1,2
      CCS 9,0,1,2
      CC[N+](C)(C)[O-] 15,0,1,2
      CC[NH3+] 10,0,1,2 35,6,1,2 175,1,2,8
      CCc1ccccc1 11,0,1,2
      CCl 30,2,0,1
      CCn1cccc1 12,0,1,2 37,10,1,2 196,1,2,3 199,3,2,6 235,12,3,2 242,2,3,4
      CF 29,2,0,1
      CN(C)C=O 126,0,1,2
      CN(O)C=O 128,0,1,2
      CNC 117,0,1,2
      CNC=C 38,4,0,1 202,0,1,7
      CNO 118,0,1,2
      CNc1ccccc1 203,0,1,2
      CO 25,2,0,1 104,0,1,5
      COC 101,0,1,2
      COC=C 102,0,1,2
      COC=O 85,7,2,1 91,1,2,3 103,0,1,2
      COc1ccccc1 105,0,1,2
      CS 31,2,0,1 137,0,1,5
      CS(=O)(=O)C 32,5,0,1 141,0,1,4 143,0,1,2 147,2,1,3
      CS(=O)(=O)N 144,0,1,4 148,2,1,4
      CS(=O)(=O)O 113,1,4,8 142,0,1,4 146,4,1,2
      CSC 134,0,1,2
      CSS 135,0,1,2
      CSc1ccccc1 136,0,1,2
      C[N+](C)(C)[O-] 266,0,1,2
      C[NH+]=C 40,3,0,1 217,0,1,2 218,0,1,6
      C[NH+]=C(N)N 42,5,0,1 225,0,1,8 226,0,1,2 227,9,3,10 228,8,1,2 231,1,2,3
      C[NH+]=CN 41,4,0,1 221,0,1,7 222,0,1,2 223,9,3,10 224,7,1,2 229,8,2,1 230,1,2,3
      C[NH2+]C 174,0,1,2
      C[NH2+][O-] 43,3,0,1 267,0,1,6 268,0,1,2 269,6,1,7 270,6,1,2
      Cc1ccccc1 36,7,0,1 177,0,1,2
      ClC1CCC1 157,5,1,0 162,0,1,2
      ClCCl 47,0,1,2
      FCF 46,0,1,2
      N 123,1,0,2
      N1CCC1 121,1,0,3 122,1,0,4 156,5,1,0 161,0,1,2
      N=C(N)N 100,2,1,3
      NC(=O)N 98,0,1,3
      NC=N 89,5,1,0 97,2,1,0 205,1,0,3
      NC=O 88,5,1,0 94,2,1,0 132,1,0,3 133,3,0,4
      NO 111,0,1,4 120,1,0,2
      NS(=O)(=O)N 149,0,1,4
      Nc1ccccc1 189,2,1,0 207,7,0,1
      O 273,1,0,2
      O1CCC1 114,1,0,3 155,4,1,0 160,0,1,2
      O=C(O)c1ccccc1 93,2,1,3
      O=C1CCC1 95,0,1,2 99,2,1,4 152,1,2,5 153,1,2,3
      O=C1OCC1 92,2,1,4 108,1,2,3
      O=CC(=O)O 82,1,2,4
      O=CC=O 81,2,1,4 83,2,1,0
      O=CCNC=O 23,1,2,3
      O=CNC=O 130,1,2,3
      O=COc1ccccc1 110,1,2,3
      OCC=O 22,2,1,0
      OCO 44,0,1,2
      OCc1ccccc1 45,0,1,2
      ONC=O 112,1,0,4 131,2,1,0
      OS(=O)(=O)O 145,0,1,4
      Oc1ccccc1 115,7,0,1 185,0,1,2
      S 140,1,0,2
      SS 138,1,0,2
      Sc1ccccc1 139,1,0,7 186,0,1,2
      [NH4+] 176,1,0,2
      [O-]C=O 210,3,1,0 211,0,1,2
      [O-][n+]1ccccc1 184,7,2,1 192,3,2,1 271,0,1,2 272,2,1,6
      [OH3+] 216,1,0,2
      [nH]1cccc1 197,5,0,1
      c1[nH]cc[nH+]1 274,7,2,3 275,7,2,1 276,3,2,1 277,5,0,1 278,1,0,4 279,6,1,2 280,6,1,0 281,2,1,0
      c1cc2[nH]cnc2cc1 240,1,2,3
      c1ccc2occc2c1 182,11,2,3 183,14,8,7 190,1,2,3 191,0,8,7 241,2,3,7 252,8,7,3 253,8,7,6
      c1ccccc1 180,6,0,1 187,1,0,5
      c1cn[nH]c1 198,7,3,2 200,4,3,2 258,3,2,1
      c1cnoc1 234,4,3,2 237,7,4,3 238,7,4,0 246,3,4,0 248,5,0,4 249,5,0,1 250,6,1,2 254,4,0,1 256,0,1,2 261,3,2,1
      c1cnsc1 215,4,3,2 236,7,4,3 244,3,4,0 260,3,2,1
      c1cocn1 233,1,2,3 239,7,3,4 247,2,3,4 251,5,0,4 255,1,0,4 262,3,4,0
      c1cscn1 214,1,2,3 245,2,3,4
      c1n[nH]cn1 243,2,3,4 257,1,0,4
      c1n[nH]nc1 201,1,2,3
      c1nn[nH]c1 259,3,2,1 264,0,1,2
      c1nnco1 263,0,1,2
      c1nnno1 265,3,2,1
      n1ccccc1 181,6,1,0 188,2,1,0 194,1,0,5
      n1cnccc1 193,0,1,2
      n1ncccc1 195,5,0,1
      """;

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var structure = new SmilesParser().parseMolecule(smiles);
    assertNotNull(structure, smiles);
    ConformerGenerator.addHydrogenAtoms(structure);
    structure.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(structure);
  }

  private static List<double[]> rows(String name, int count) throws IOException {
    var root = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94");
    var lines = Files.readAllLines(root.resolve(name + ".csv"));
    assertEquals(count + 2, lines.size());
    assertEquals(count, Integer.parseInt(lines.getFirst()));
    return lines.stream()
        .skip(2)
        .map(line -> Arrays.stream(line.split(",")).mapToDouble(Double::parseDouble).toArray())
        .toList();
  }

  private record Key(int type, int i, int j, int k) {
    static Key bond(int type, int a, int b) {
      return new Key(type, Math.min(a, b), Math.max(a, b), -1);
    }
  }

  private record Expected(
      int row, Key key, double ki, double kk, double ri, double rk, double angle) {}

  private static List<Expected> parameters() throws IOException {
    Map<Key, Double> lengths = new HashMap<>(), angles = new HashMap<>();
    for (var x : rows("bond", 493)) {
      assertNull(lengths.put(Key.bond((int) x[0], (int) x[1], (int) x[2]), x[4]));
    }
    for (var x : rows("angle", 2342)) {
      assertNull(angles.put(new Key((int) x[0], (int) x[1], (int) x[2], (int) x[3]), x[5]));
    }
    var result = new ArrayList<Expected>();
    for (var x : rows("stbn", 282)) {
      int type = (int) x[0], i = (int) x[1], j = (int) x[2], k = (int) x[3];
      int angleClass =
          switch (type) {
            case 0, 4 -> type;
            case 1, 2 -> 1;
            case 5 -> 3;
            default -> throw new AssertionError(type);
          };
      var key = new Key(type, i, j, k);
      result.add(
          new Expected(
              result.size(),
              key,
              x[4],
              x[5],
              lengths.getOrDefault(Key.bond(type == 1 ? 1 : 0, i, j), Double.NaN),
              lengths.getOrDefault(Key.bond(type == 2 ? 1 : 0, j, k), Double.NaN),
              angles.getOrDefault(new Key(angleClass, i, j, k), Double.NaN)));
    }
    return result;
  }

  private static Key actual(Tables t, MMFFMolecule m, int i, int j, int k) {
    return new Key(
        Angle.getStbnType(t, m, i, j, k), m.getAtomType(i), m.getAtomType(j), m.getAtomType(k));
  }

  private static void selection(
      Tables t, MMFFMolecule m, int i, int j, int k, Expected q, String label) {
    assertEquals(q.key, actual(t, m, i, j, k), label);
    assertEquals(q.key.type == 1 ? 1 : 0, Bond.getType(t, m, i, j), label);
    assertEquals(q.key.type == 2 ? 1 : 0, Bond.getType(t, m, j, k), label);
    assertEquals(q.key.type, Angle.getStbnType(t, m, k, j, i), label);
    assertEquals(q.row, t.stbn.index(m, i, j, k), label);
    assertEquals(q.row, t.stbn.index(m, k, j, i), label);
    assertEquals(q.ki, t.stbn.kba(m, i, j, k), label);
    assertEquals(q.kk, t.stbn.kba(m, k, j, i), label);
  }

  @Test
  void explicitParametersInBothOrders() throws Exception {
    var expected = parameters();
    assertEquals(132, CASES.lines().count());
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      Set<Integer> visited = new HashSet<>();
      int asymmetric = 0, negative = 0, absent = 0;
      for (String line : CASES.lines().toList()) {
        var fields = line.split(" ");
        var m = molecule(fields[0]);
        var terms = StretchBend.findIn(t, m);
        for (int f = 1; f < fields.length; f++) {
          var tuple = Arrays.stream(fields[f].split(",")).mapToInt(Integer::parseInt).toArray();
          var q = expected.get(tuple[0]);
          int i = tuple[1], j = tuple[2], k = tuple[3];
          String label = variant + " " + fields[0] + " " + fields[f];
          assertTrue(visited.add(q.row), label);
          selection(t, m, i, j, k, q, label);
          if (q.ki != q.kk) asymmetric++;
          if (q.ki < 0) negative++;
          if (q.kk < 0) negative++;
          var hits =
              terms.stream()
                  .filter(b -> b.a2 == j && ((b.a1 == i && b.a3 == k) || (b.a1 == k && b.a3 == i)))
                  .toList();
          if (q.ki == 0 && q.kk == 0) {
            assertTrue(hits.isEmpty(), label);
            absent++;
          } else {
            assertEquals(1, hits.size(), label);
            var hit = hits.getFirst();
            assertEquals(hit.a1 == i ? q.ki : q.kk, hit.kba_ijk, label);
            assertEquals(hit.a1 == i ? q.kk : q.ki, hit.kba_kji, label);
          }
          coupling(t, m, i, j, k, q, label);
        }
      }
      assertEquals(223, asymmetric);
      assertEquals(52, negative);
      assertEquals(1, absent);
      assertEquals(277, visited.size());
      var leftover = new TreeSet<Integer>();
      for (var q : expected) if (!visited.contains(q.row)) leftover.add(q.row);
      assertEquals(Set.of(116, 170, 212, 213, 232), leftover);
    }
  }

  private static void coupling(
      Tables t, MMFFMolecule m, int i, int j, int k, Expected q, String label) {
    var forward = new StretchBend(t, m, i, j, k);
    var reverse = new StretchBend(t, m, k, j, i);
    assertEquals(q.angle, forward.theta0, label);
    assertEquals(q.angle, reverse.theta0, label);
    assertEquals(q.ri, forward.r0i, label);
    assertEquals(q.rk, forward.r0k, label);
    assertEquals(q.rk, reverse.r0i, label);
    assertEquals(q.ri, reverse.r0k, label);

    // The mixed derivative d²E/(dr dθ) gives the signed coupling.
    // The potential is bilinear in those internal coordinates, so a
    // finite rectangle gives this derivative without a truncation error.
    double bend = 2 * Math.atan2(3, 4);
    double[] changes = new double[2];
    for (int sign : new int[] {-1, 1}) {
      double cosine = sign * .6;
      double[] energies = new double[3];
      for (int stretch = 0; stretch < 3; stretch++) {
        double di = stretch == 1 ? .125 : 0, dk = stretch == 2 ? -.125 : 0;
        double[] p = new double[3 * m.getAllAtoms()];
        p[3 * i] = q.ri + di;
        p[3 * k] = cosine * (q.rk + dk);
        p[3 * k + 2] = .8 * (q.rk + dk);
        double theta = Math.atan2(.8, cosine);
        double factor = 143.9325 * (theta - Math.toRadians(q.angle));
        double expected = factor * (q.ki * di + q.kk * dk);
        energies[stretch] = forward.getEnergy(p);
        assertEquals(expected, energies[stretch], 2e-13, label);
        assertEquals(expected, reverse.getEnergy(p), 2e-13, label);
        var g = new double[p.length];
        forward.getGradient(p, g);
        var reversed = new double[p.length];
        reverse.getGradient(p, reversed);
        assertArrayEquals(g, reversed, 5e-13, label);
        // Project each gradient onto the corresponding unit bond vector.
        assertEquals(factor * q.ki, g[3 * i], 5e-13, label);
        assertEquals(factor * q.kk, cosine * g[3 * k] + .8 * g[3 * k + 2], 5e-13, label);
        for (int axis = 0; axis < 3; axis++)
          assertEquals(0, g[3 * i + axis] + g[3 * j + axis] + g[3 * k + axis], 5e-13, label);
      }
      for (int side = 0; side < 2; side++)
        changes[side] -= sign * (energies[side + 1] - energies[0]);
    }
    assertEquals(q.ki, changes[0] / (.125 * bend * 143.9325), 3e-14, label);
    assertEquals(q.kk, changes[1] / (-.125 * bend * 143.9325), 3e-14, label);
  }

  private record Near(
      int unused,
      Key unusedKey,
      String smiles,
      int i,
      int j,
      int k,
      Key actualKey,
      int selected,
      double ki,
      double kk) {}

  @Test
  void closeKeysHaveSeparateMolecularOutcomes() throws Exception {
    var expected = parameters();
    var examples =
        List.of(
            new Near(
                116, new Key(0, 31, 6, 31), "O", 1, 0, 2, new Key(0, 31, 70, 31), 273, .21, .21),
            new Near(170, new Key(0, 5, 26, 5), "P", 1, 0, 2, new Key(0, 71, 26, 71), -1, 0, 0),
            new Near(
                212,
                new Key(0, 18, 43, 23),
                "NS(=O)(=O)C",
                1,
                0,
                5,
                new Key(0, 18, 43, 28),
                -1,
                .35,
                .05),
            new Near(
                213,
                new Key(0, 23, 43, 23),
                "NS(=O)(=O)C",
                5,
                0,
                6,
                new Key(0, 28, 43, 28),
                -1,
                .15,
                .15),
            new Near(
                232,
                new Key(0, 58, 57, 58),
                "C(=[NH2+])([n+]1ccccc1)[n+]1ccccc1",
                2,
                0,
                8,
                new Key(3, 58, 57, 58),
                -1,
                .30,
                .30));
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (var n : examples) {
        var m = molecule(n.smiles);
        assertEquals(n.unusedKey, expected.get(n.unused).key);
        assertEquals(n.actualKey, actual(t, m, n.i, n.j, n.k));
        assertNotEquals(n.unusedKey, n.actualKey);
        assertTrue(StretchBend.valid(t, m, n.i, n.j, n.k));
        assertEquals(n.selected, t.stbn.index(m, n.i, n.j, n.k));
        assertEquals(n.selected, t.stbn.index(m, n.k, n.j, n.i));
        assertEquals(n.ki, t.stbn.kba(m, n.i, n.j, n.k));
        assertEquals(n.kk, t.stbn.kba(m, n.k, n.j, n.i));
      }
    }
  }

  private record RingCase(String smiles, int i, int j, int k, Key key, int angle, int ij, int jk) {}

  @Test
  void conjugatedRingClassesUseDefaultsInBothDirections() throws Exception {
    var examples =
        List.of(
            new RingCase("C=C1C(=C)C1", 2, 1, 4, new Key(6, 2, 2, 22), 5, 1, 0),
            new RingCase("C1=CC1=O", 0, 1, 2, new Key(7, 2, 2, 3), 5, 0, 1),
            new RingCase("C1=CC1=O", 1, 2, 0, new Key(8, 2, 3, 2), 6, 1, 1),
            new RingCase("C1=CC(=O)C1", 0, 1, 2, new Key(9, 30, 30, 3), 7, 0, 1),
            new RingCase("C1=CC(=O)C1", 1, 2, 4, new Key(10, 30, 3, 20), 7, 1, 0),
            new RingCase("C=C1C(=C)C(=C)C1", 1, 2, 4, new Key(11, 30, 30, 30), 8, 1, 1));
    for (String variant : VARIANTS) {
      var t = Tables.newMMFF94(variant);
      for (var r : examples) {
        var m = molecule(r.smiles);
        assertEquals(r.key, actual(t, m, r.i, r.j, r.k));
        assertEquals(r.angle, Angle.getType(t, m, r.i, r.j, r.k));
        assertEquals(r.ij, Bond.getType(t, m, r.i, r.j));
        assertEquals(r.jk, Bond.getType(t, m, r.j, r.k));
        for (boolean reversed : new boolean[] {false, true}) {
          int i = reversed ? r.k : r.i, k = reversed ? r.i : r.k;
          assertEquals(r.key.type, Angle.getStbnType(t, m, i, r.j, k));
          assertEquals(-1, t.stbn.index(m, i, r.j, k));
          assertEquals(.30, t.stbn.kba(m, i, r.j, k));
        }
      }
    }
  }

  private record AngleAtoms(int i, int j, int k) {}

  @Test
  void oneTermPerNonzeroAngle() throws Exception {
    var structures = new TreeSet<String>();
    CASES.lines().forEach(line -> structures.add(line.split(" ")[0]));
    structures.addAll(
        List.of(
            "P",
            "NS(=O)(=O)C",
            "C(=[NH2+])([n+]1ccccc1)[n+]1ccccc1",
            "C=C1C(=C)C1",
            "C1=CC1=O",
            "C1=CC(=O)C1",
            "C=C1C(=C)C(=C)C1"));
    assertEquals(139, structures.size());
    for (String variant : VARIANTS) {
      int angles = 0, emitted = 0;
      var t = Tables.newMMFF94(variant);
      for (var smiles : structures) {
        var m = molecule(smiles);
        var expected = new HashSet<AngleAtoms>();
        for (int j = 0; j < m.getAllAtoms(); j++) {
          var adjacent = new ArrayList<Integer>();
          for (int b = 0; b < m.getAllBonds(); b++) {
            if (m.getBondAtom(0, b) == j) adjacent.add(m.getBondAtom(1, b));
            if (m.getBondAtom(1, b) == j) adjacent.add(m.getBondAtom(0, b));
          }
          for (int i : adjacent)
            for (int k : adjacent)
              if (i < k) {
                angles++;
                // The H-P-H defaults and the three interior angles of each
                // cyclopropane have zero coupling in both directions.
                if (smiles.equals("P")) continue;
                if (smiles.equals("C1CC1") && k < 3) continue;
                if (smiles.equals("CC1CC1") && i >= 1 && k <= 3) continue;
                expected.add(new AngleAtoms(i, j, k));
              }
        }
        for (var b : StretchBend.findIn(t, m)) {
          var a = new AngleAtoms(Math.min(b.a1, b.a3), b.a2, Math.max(b.a1, b.a3));
          assertTrue(expected.remove(a), () -> smiles + " " + a);
          emitted++;
        }
        assertTrue(expected.isEmpty(), () -> smiles + " " + expected);
      }
      assertEquals(1960, angles);
      assertEquals(1951, emitted);
    }
  }
}
