import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;

class CatalystStereoTest {
  private static StereoMolecule parse(String smiles) {
    var molecule = new SmilesParser().parseMolecule(smiles);
    assertNotNull(molecule, smiles);
    return molecule;
  }

  private static Reaction fixture(String... catalysts) {
    var r = new Reaction();
    r.addReactant(parse("CO"));
    r.addProduct(parse("C=O"));
    for (int i = 0; i < 2; i++) {
      var m = r.getMolecule(i);
      m.setAtomMapNo(0, 7, false);
      m.setAtomMapNo(1, 11, false);
    }
    for (String s : catalysts) r.addCatalyst(parse(s));
    return r;
  }

  private static void checkMaps(Reaction decoded, boolean include) {
    assertEquals(1, decoded.getReactants());
    assertEquals(1, decoded.getProducts());
    for (int i = 0; i < 2; i++) {
      var m = decoded.getMolecule(i);
      assertEquals(2, m.getAllAtoms());
      assertEquals(i + 1, m.getBondOrder(0));
      for (int j = 0; j < 2; j++) {
        int label = m.getAtomicNo(j) == 6 ? 7 : 11;
        assertEquals(include ? label : 0, m.getAtomMapNo(j));
      }
    }
    for (int i = 0; i < decoded.getCatalysts(); i++) {
      var c = decoded.getCatalyst(i);
      for (int j = 0; j < c.getAllAtoms(); j++) assertEquals(0, c.getAtomMapNo(j));
    }
  }

  // Convert index-relative atom parity to the ordering I, Br, Cl, F.
  private static void tetra(StereoMolecule m, boolean s, boolean hasGeometry) {
    m.ensureHelperArrays(cHelperParities);
    assertEquals(5, m.getAllAtoms());
    assertEquals(4, m.getAllBonds());
    int[] order = new int[4];
    int center = -1, n = 0;
    for (int j = 0; j < 5; j++) {
      if (m.getAtomicNo(j) == 6) center = j;
      else order[n++] = m.getAtomicNo(j);
    }
    assertEquals(4, m.getConnAtoms(center));
    int changes = 0;
    for (int j = 1; j < 4; j++) for (int i = 0; i < j; i++) if (order[i] < order[j]) changes++;
    Arrays.sort(order);
    assertArrayEquals(new int[] {9, 17, 35, 53}, order);
    boolean clockwise = s == (changes % 2 == 1);
    assertEquals(clockwise ? cAtomParity1 : cAtomParity2, m.getAtomParity(center));
    if (hasGeometry) {
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(s ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(center));
    }
  }

  @Test
  void ligandOrderAndMaps() {
    String[] groups = {"I", "Br", "Cl", "F"};
    String left = parse("I[C@](Br)(Cl)F").getIDCode();
    String right = parse("I[C@@](Br)(Cl)F").getIDCode();
    assertNotEquals(left, right);
    int traversals = 0;
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++)
        for (int c = 0; c < 4; c++)
          for (int d = 0; d < 4; d++) {
            int[] p = {a, b, c, d};
            if (Arrays.stream(p).distinct().count() < 4) continue;
            int inversions = 0;
            for (int i = 1; i < 4; i++) for (int j = 0; j < i; j++) if (p[i] < p[j]) inversions++;
            for (String mark : List.of("@", "@@")) {
              String input =
                  groups[a] + "[C" + mark + "](" + groups[b] + ")(" + groups[c] + ")" + groups[d];
              boolean s = mark.equals("@") == (inversions % 2 == 0);
              var r = fixture(input);
              var m = r.getCatalyst(0);
              tetra(m, s, true);
              String[] ref = encode(r, false);
              assertEquals(s ? left : right, ref[4], input);
              for (int j = 0; j < 5; j++) m.setAtomMapNo(j, 31 + j, false);
              // The mapping channel contains participant labels only.
              assertArrayEquals(ref, encode(r, false));
              for (int mode : new int[] {INCLUDE_CATALYSTS, INCLUDE_ALL}) {
                String encoded = encode(r, false, mode);
                var raw = decode(encoded, INCLUDE_ALL, null);
                var drawn = decode(encoded, true);
                for (var out : List.of(raw, drawn)) {
                  assertEquals(1, out.getCatalysts());
                  checkMaps(out, (mode & INCLUDE_MAPPING) != 0);
                  tetra(out.getCatalyst(0), s, out == drawn);
                }
                assertEquals(ref[4], encode(drawn, false)[4]);
                assertEquals(0, decode(encoded, INCLUDE_DEFAULT, null).getCatalysts());
              }
              for (int j = 0; j < 5; j++) assertEquals(31 + j, m.getAtomMapNo(j));
              traversals++;
            }
          }
    assertEquals(48, traversals);
  }

  private static void alkene(StereoMolecule m, boolean e, boolean hasGeometry) {
    m.ensureHelperArrays(cHelperParities);
    assertEquals(4, m.getAllAtoms());
    assertEquals(3, m.getAllBonds());
    int doubleBond = -1;
    for (int i = 0; i < 3; i++) if (m.getBondOrder(i) == 2) doubleBond = i;
    assertTrue(doubleBond >= 0);
    assertEquals(e ? cBondParityEor1 : cBondParityZor2, m.getBondParity(doubleBond));
    if (hasGeometry) {
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(e ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(doubleBond));
    }
  }

  @Test
  void mixedChannels() {
    String[] catalysts = {
      "I[C@](Br)(Cl)F", "F/C=C/Cl", "I[C@@](Br)(Cl)F", "F/C=C\\Cl", "I[C@](Br)(Cl)F"
    };
    String[] ids = Arrays.stream(catalysts).map(s -> parse(s).getIDCode()).toArray(String[]::new);
    assertEquals(4, Set.of(ids[0], ids[1], ids[2], ids[3]).size());
    for (boolean absolute : new boolean[] {false, true}) {
      var r = fixture(catalysts);
      String[] f = encode(r, absolute);
      String whole = encode(r, absolute, INCLUDE_ALL);
      var extract = decodeCatalysts(whole.getBytes(UTF_8));
      assertEquals(5, extract.length);
      for (int i = 0; i < 5; i++) assertEquals(ids[i], extract[i].getIDCode());
      for (boolean invent : new boolean[] {false, true}) {
        var combined = decode(whole, invent);
        var text = decode(f[0], f[1], f[2], null, f[4], invent, null);
        var bytes =
            decode(
                f[0].getBytes(UTF_8),
                f[1].getBytes(UTF_8),
                f[2].getBytes(UTF_8),
                null,
                f[4].getBytes(UTF_8),
                invent);
        for (var out : List.of(combined, text, bytes)) {
          checkMaps(out, true);
          assertEquals(5, out.getCatalysts());
          boolean geometry = invent || absolute;
          tetra(out.getCatalyst(0), true, geometry);
          alkene(out.getCatalyst(1), true, geometry);
          tetra(out.getCatalyst(2), false, geometry);
          alkene(out.getCatalyst(3), false, geometry);
          tetra(out.getCatalyst(4), true, geometry);
          if (geometry) assertEquals(String.join("+", ids), encode(out, false)[4]);
        }
      }
    }
  }

  private static int[] vertex(int z) {
    return switch (z) {
      case 6 -> new int[] {0, 0, 0};
      case 53 -> new int[] {1, 1, 1};
      case 35 -> new int[] {1, -1, -1};
      case 17 -> new int[] {-1, 1, -1};
      case 9 -> new int[] {-1, -1, 1};
      default -> throw new AssertionError(z);
    };
  }

  private static StereoMolecule spatial(int sign) {
    var m = new StereoMolecule();
    int center = m.addAtom(6);
    for (int z : new int[] {53, 35, 17, 9}) m.addBond(center, m.addAtom(z), 1);
    for (int i = 0; i < m.getAllAtoms(); i++) {
      var v = vertex(m.getAtomicNo(i));
      m.setAtomX(i, 3 + v[0]);
      m.setAtomY(i, -2 + v[1]);
      m.setAtomZ(i, 1 + sign * v[2]);
    }
    return m;
  }

  @Test
  void absoluteCatalystGeometry() {
    var r = fixture();
    r.addCatalyst(spatial(1));
    r.addCatalyst(spatial(-1));
    String[] fields = encode(r, true);
    String whole = encode(r, true, INCLUDE_ALL);
    var bytes =
        decode(
            fields[0].getBytes(UTF_8),
            fields[1].getBytes(UTF_8),
            fields[2].getBytes(UTF_8),
            null,
            fields[4].getBytes(UTF_8),
            false);
    for (var out : List.of(bytes, decode(whole, false), decode(whole, INCLUDE_ALL, null))) {
      assertEquals(2, out.getCatalysts());
      for (int i = 0; i < 2; i++) {
        var m = out.getCatalyst(i);
        assertTrue(m.is3D());
        int sign = i == 0 ? 1 : -1;
        for (int a = 0; a < m.getAllAtoms(); a++) {
          var v = vertex(m.getAtomicNo(a));
          assertEquals(3 + v[0], m.getAtomX(a), 0.056);
          assertEquals(-2 + v[1], m.getAtomY(a), 0.056);
          assertEquals(1 + sign * v[2], m.getAtomZ(a), 0.056);
        }
        tetra(m, i == 0, true);
      }
    }
    // Coordinate invention requests a 2D rendition even for 3D input.
    var drawn = decodeCatalysts(whole.getBytes(UTF_8));
    assertEquals(2, drawn.length);
    for (int i = 0; i < 2; i++) {
      assertFalse(drawn[i].is3D());
      tetra(drawn[i], i == 0, true);
    }
  }
}
