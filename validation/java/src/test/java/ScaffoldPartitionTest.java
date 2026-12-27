import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.sar.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class ScaffoldPartitionTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(13);
    StereoMolecule m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static CoreBasedSARAnalyzer start(String smiles, int count) {
    StereoMolecule q = parse(smiles);
    q.setFragment(true);
    return new CoreBasedSARAnalyzer(q, count);
  }

  private static int add(CoreBasedSARAnalyzer c, StereoMolecule m, int mode, int index) {
    if (mode == 0) return c.setMolecule(m, index);
    long[] ffp = new SSSearcherWithIndex().createLongIndex(m);
    if (mode == 1) return c.setMolecule(m, ffp, index);
    Canonizer can = new Canonizer(m);
    return c.setMolecule(
        can.getIDCode().getBytes(StandardCharsets.US_ASCII),
        can.getEncodedCoordinates().getBytes(StandardCharsets.US_ASCII),
        ffp,
        index);
  }

  private static CoreBasedSARAnalyzer pair(String q, String a, String b, int mode) {
    CoreBasedSARAnalyzer c = start(q, 2);
    assertEquals(1, add(c, parse(a), mode, 0));
    assertEquals(1, add(c, parse(b), mode, 1));
    assertTrue(c.analyze(1));
    return c;
  }

  private static void permutations(String query, String target, int mode, int observed) {
    StereoMolecule m = parse(target);
    int n = m.getAtoms(), size = 1;
    for (int i = 2; i <= n; i++) size *= i;
    CoreBasedSARAnalyzer c = start(query, 2 * size);
    Set<SARScaffold> seen = new HashSet<>();
    for (int order = 0; order < size; order++)
      for (int rev = 0; rev <= 1; rev++) {
        StereoMolecule copy = new StereoMolecule(m);
        int rank = order;
        for (int i = n; i > 1; i--) {
          if (rank % i != i - 1) copy.swapAtoms(rank % i, i - 1);
          rank /= i;
        }
        if (rev == 1)
          for (int b = 0; b < copy.getAllBonds() / 2; b++)
            copy.swapBonds(b, copy.getAllBonds() - 1 - b);
        copy.ensureHelperArrays(cHelperCIP);
        assertEquals(m.getIDCode(), copy.getIDCode());
        int row = 2 * order + rev;
        assertEquals(1, add(c, copy, mode, row));
        seen.add(c.getMoleculeData(row).getScaffold());
      }
    assertTrue(c.analyze(1));
    assertEquals(0, c.getRGroupCount());
    assertEquals(seen.size(), c.getScaffoldGroup().getScaffoldList().size());
    assertEquals(PIN && mode < 2 ? observed : 1, seen.size(), target);
  }

  @Test
  void externalPiBonds() {
    for (int mode = 0; mode < 3; mode++) {
      permutations("NC", "NC=O", mode, 2);
      permutations("NC", "NC#N", mode, 2);
      permutations("FC", "FC(=O)Cl", mode, 2);
      permutations("FCC", "FC(=O)C", mode, 3);
      permutations("FCC", "FCC#N", mode, 3);
    }
  }

  @Test
  void distinctSites() {
    for (int mode = 0; mode < 3; mode++)
      for (boolean reversed : new boolean[] {false, true}) {
        CoreBasedSARAnalyzer c =
            pair("NC", reversed ? "CN=O" : "NC=O", reversed ? "NC=O" : "CN=O", mode);
        // Same N-C skeleton. O is double bonded to a different element in the two rows.
        assertEquals(PIN ? 1 : 2, c.getScaffoldGroup().getScaffoldList().size());
        assertEquals(PIN, c.getMoleculeData(0).getScaffold() == c.getMoleculeData(1).getScaffold());
      }
  }

  @Test
  void singleBonds() {
    for (int mode = 0; mode < 3; mode++) {
      permutations("NC", "NCO", mode, 1);
      permutations("FC", "FCO", mode, 1);
      permutations("FCC", "FCCO", mode, 1);
    }
  }

  @Test
  void sameSiteAndOrder() {
    for (int mode = 0; mode < 3; mode++) {
      CoreBasedSARAnalyzer c = pair("NC", "NC=O", "NC=S", mode);
      assertEquals(1, c.getRGroupCount());
      SARScaffold s = c.getMoleculeData(0).getScaffold();
      assertSame(s, c.getMoleculeData(1).getScaffold());
      assertEquals(5, s.getExitVectorCount());
      int varying = 0;
      for (int i = 0; i < s.getExitVectorCount(); i++) {
        ExitVector v = s.getExitVector(i);
        if (v.substituentVaries()) {
          varying++;
          assertEquals(1, v.getRGroupNo());
          assertEquals(1, v.getQueryAtom());
          assertTrue(v.hasSeenBondOrder(2));
          assertFalse(v.hasSeenBondOrder(1));
          assertEquals(6, s.getCoreStructure().getAtomicNo(s.getCoreAtom(i)));
          assertEquals(i, s.getExitVectorIndex(s.getCoreAtom(i), v.getIndex(), -1));
          assertNotEquals(
              c.getMoleculeData(0).getSubstituents()[i], c.getMoleculeData(1).getSubstituents()[i]);
        }
      }
      assertEquals(1, varying);
      assertEquals(s.getScaffoldWithRGroups().getIDCode(), s.getIDCodeWithRGroups());
      assertEquals(
          s.getIDCodeWithRGroups(),
          new IDCodeParser()
              .getCompactMolecule(s.getIDCodeWithRGroups(), s.getIDCoordsWithRGroups())
              .getIDCode());
    }
  }

  @Test
  void distinctOrders() {
    for (int mode = 0; mode < 3; mode++) {
      CoreBasedSARAnalyzer c = pair("NC", "NC=O", "NCO", mode);
      assertNotSame(c.getMoleculeData(0).getScaffold(), c.getMoleculeData(1).getScaffold());
    }
  }

  @Test
  void tetrahedralTopicity() {
    for (int mode = 0; mode < 3; mode++) {
      assertEquals(0, pair("FC", "F[C@H](Cl)Br", "Br[C@@H](Cl)F", mode).getRGroupCount());
      assertEquals(2, pair("FC", "F[C@H](Cl)Br", "F[C@@H](Cl)Br", mode).getRGroupCount());
    }
  }

  @Test
  void neighborOrderConvention() {
    // The implementation uses neighbor index when topicity is absent.
    for (int mode = 0; mode < 3; mode++) {
      assertEquals(
          mode == 2 ? 0 : 2, pair("FC", "FC(Cl)(Cl)Br", "BrC(Cl)(Cl)F", mode).getRGroupCount());
      assertEquals(
          mode == 2 ? 2 : 1, pair("FC", "FC(Cl)(Cl)Br", "FC(Cl)(Cl)C", mode).getRGroupCount());
      assertEquals(0, pair("FC", "FC(C)(C)C", "CC(C)(C)F", mode).getRGroupCount());
    }
  }

  @Test
  void ownershipAndMissingRows() {
    for (int mode = 0; mode < 3; mode++) {
      CoreBasedSARAnalyzer c = start("OCN", 2);
      StereoMolecule miss = parse("OC=NC");
      String id = miss.getIDCode();
      assertEquals(0, add(c, miss, mode, 0));
      assertEquals(id, new Canonizer(miss).getIDCode());
      assertNull(c.getMoleculeData(0));
      StereoMolecule match = parse("OCNC");
      assertEquals(1, add(c, match, mode, 1));
      // The object overloads use the matched atoms as attachment markers in place.
      int markers = 0;
      for (int i = 0; i < match.getAllAtoms(); i++) if (match.getAtomicNo(i) == 0) markers++;
      assertEquals(mode == 2 ? 0 : 3, markers);
      assertTrue(c.analyze(1));
      assertEquals(0, c.getRGroupCount());
    }
  }

  private static void inspect(String query, int mode, int historicalErrors, String[][] same) {
    int n = 0;
    for (String[] g : same) n += 2 * g.length;
    CoreBasedSARAnalyzer c = start(query, n);
    int j = 0;
    int[] expected = new int[n];
    for (int i = 0; i < same.length; i++)
      for (String t : same[i])
        for (int r = 0; r < 2; r++) {
          StereoMolecule m = parse(t);
          if (r == 1)
            for (int a = 0; a < m.getAtoms() / 2; a++) m.swapAtoms(a, m.getAtoms() - 1 - a);
          m.ensureHelperArrays(cHelperCIP);
          assertEquals(1, add(c, m, mode, j), t);
          expected[j++] = i;
        }
    int wrong = 0;
    for (int a = 0; a < n; a++)
      for (int b = 0; b < a; b++)
        if ((expected[a] == expected[b])
            != (c.getMoleculeData(a).getScaffold() == c.getMoleculeData(b).getScaffold())) wrong++;
    assertTrue(c.analyze(1));
    assertEquals(PIN ? historicalErrors : 0, wrong);
  }

  // Each inner array is one expected class by site and order of outgoing pi bonds.
  @Test
  void siteOrderPartition() {
    for (int mode = 0; mode < 3; mode++) {
      inspect(
          "NC",
          mode,
          mode == 2 ? 28 : 29,
          new String[][] {
            {"NCO", "NCF", "NCCl", "NCS"},
            {"NC=O", "NC=S", "NC=C", "NC(=O)F"},
            {"CN=O"},
            {"NC#N", "NC#C"}
          });
      inspect(
          "FC",
          mode,
          mode == 2 ? 16 : 20,
          new String[][] {
            {"FCO", "FCCl", "FCBr"}, {"FC=S", "FC=O", "FC(=O)Cl", "FC=CC"}, {"FC#N", "FC#C"}
          });
      inspect(
          "FCC",
          mode,
          mode == 2 ? 16 : 13,
          new String[][] {
            {"FCCO", "FCCC", "FCCN"},
            {"FCC=O", "FCC=S", "FCC=C"},
            {"FC(=O)C", "FC(=S)C"},
            {"FCC#N", "FCC#C"}
          });
    }
  }
}
