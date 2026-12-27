import static com.actelion.research.chem.IsomericSmilesCreator.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class LargeStereoTest {
  private static StereoMolecule read(String text) throws Exception {
    var m = new StereoMolecule();
    var p = new SmilesParser();
    p.setRandomSeed(42);
    p.parse(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static int[] mapped(StereoMolecule m, int n, boolean withOrigin) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(n, m.getAllAtoms());
    int[] index = new int[n];
    Arrays.fill(index, -1);
    for (int i = 0; i < n; i++) {
      int k = m.getAtomMapNo(i) - 1;
      assertTrue(k >= 0 && k < n);
      assertEquals(-1, index[k]);
      index[k] = i;
      assertEquals(withOrigin && (k & 1) == 0, m.isAutoMappedAtom(i));
      assertEquals(0, m.getAtomCharge(i));
      assertEquals(0, m.getAtomRadical(i));
    }
    return index;
  }

  private static void bond(StereoMolecule m, int a, int b, int order) {
    int i = m.getBond(a, b);
    assertTrue(i >= 0);
    assertEquals(order, m.getBondOrder(i));
  }

  private static void peptideGraph(StereoMolecule m, int n, boolean withOrigin) {
    int[] index = mapped(m, n, withOrigin);
    assertEquals(n - 1, m.getBonds());
    int residues = (n + 3) / 5;
    int gly = 5 * residues + 1 - n;
    int k = 0;
    for (int j = 0; j < residues; j++) {
      boolean alanine = j >= gly;
      int nitrogen = index[k++], alpha = index[k++];
      assertEquals(7, m.getAtomicNo(nitrogen));
      assertEquals(j == 0 ? 2 : 1, m.getAllHydrogens(nitrogen));
      assertEquals(6, m.getAtomicNo(alpha));
      assertEquals(alanine ? 1 : 2, m.getAllHydrogens(alpha));
      bond(m, nitrogen, alpha, 1);
      // N > carbonyl C (O,O,N or O,O,O) > methyl C > H.
      // N[C@@H](C)C(=O) has the two carbon ligands in reverse priority order.
      int cip = j % 3 == 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP;
      assertEquals(alanine ? cip : cAtomCIPParityNone, m.getAtomCIPParity(alpha));
      if (alanine) {
        int methyl = index[k++];
        assertEquals(6, m.getAtomicNo(methyl));
        assertEquals(3, m.getAllHydrogens(methyl));
        bond(m, alpha, methyl, 1);
      }
      int carbonyl = index[k++], oxygen = index[k++];
      assertEquals(6, m.getAtomicNo(carbonyl));
      assertEquals(8, m.getAtomicNo(oxygen));
      bond(m, alpha, carbonyl, 1);
      bond(m, carbonyl, oxygen, 2);
      bond(m, carbonyl, index[k], 1);
    }
    assertEquals(n - 1, k);
    assertEquals(8, m.getAtomicNo(index[k]));
    assertEquals(1, m.getAllHydrogens(index[k]));
  }

  private static String mappedSmiles(StereoMolecule m) {
    return new IsomericSmilesCreator(m, MODE_INCLUDE_MAPPING).getSmiles();
  }

  @Test
  void peptide() throws Exception {
    for (int n : new int[] {127, 128, 255, 256, 511, 512}) {
      int residues = (n + 3) / 5;
      int gly = 5 * residues + 1 - n;
      var text = new StringBuilder();
      for (int i = 0; i < residues; i++)
        text.append(i < gly ? "NCC(=O)" : i % 3 == 0 ? "N[C@H](C)C(=O)" : "N[C@@H](C)C(=O)");
      var m = read(text.append('O').toString());
      String id = m.getIDCode();
      for (int i = 0; i < n; i++) m.setAtomMapNo(i, i + 1, (i & 1) == 0);
      peptideGraph(m, n, true);
      var canonical = new Canonizer(m);
      assertEquals(id, canonical.getIDCode());
      var parser = new IDCodeParser();
      var decoded = parser.getCompactMolecule(id, canonical.getEncodedCoordinates());
      parser.parseMapping(canonical.getEncodedMapping().getBytes(StandardCharsets.US_ASCII));
      peptideGraph(decoded, n, true);
      assertEquals(id, decoded.getIDCode());
      String smiles = mappedSmiles(m);
      var copy = read(smiles);
      peptideGraph(copy, n, false);
      assertEquals(id, copy.getIDCode());
      m.swapAtoms(0, n - 1);
      m.swapBonds(0, n - 2);
      peptideGraph(m, n, true);
      assertEquals(id, m.getIDCode());
      assertEquals(smiles, mappedSmiles(m));
    }
  }

  private static void hand(StereoMolecule m, int center, int cip) {
    assertEquals(256, m.getAtomMapNo(center));
    assertEquals(cip, m.getAtomCIPParity(center));
    assertEquals(m.getAtoms() - 1, m.getAtomRingSize(center));
  }

  @Test
  void remoteOxygen() throws Exception {
    for (int k : new int[] {63, 127, 255}) {
      String left = "C".repeat(k), right = left + "C";
      // The ring path containing O one level sooner outranks the other carbon path.
      // The first spelling orders F, longer path (closure), shorter path, H.
      var first = read("F[C@H:256]%99" + left + "O" + right + "%99");
      var rotated = read("O%10" + left + "[C@H:256](F)" + right + "%10");
      var mirror = read("O0" + left + "[C@@H:256](F)" + right + "0");
      hand(first, 1, cAtomCIPParityRorM);
      hand(rotated, k + 1, cAtomCIPParityRorM);
      hand(mirror, k + 1, cAtomCIPParitySorP);
      assertEquals(first.getIDCode(), rotated.getIDCode());
      assertNotEquals(first.getIDCode(), mirror.getIDCode());
      assertEquals(mappedSmiles(first), mappedSmiles(rotated));
      assertEquals(first.getIDCode(), read(mappedSmiles(rotated)).getIDCode());
    }
  }

  @Test
  void equivalentPaths() throws Exception {
    String arm = "C".repeat(127);
    var tie = read("F[CH:256]1" + arm + "O" + arm + "1");
    hand(tie, 1, cAtomCIPParityNone);
    assertFalse(tie.isAtomStereoCenter(1));
    assertFalse(mappedSmiles(tie).contains("@"));
  }
}
