import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RootedRingTest {
  static StereoMolecule build(int n, int w) {
    var m = new StereoMolecule();
    double r = .75 / Math.sin(Math.PI / n);
    for (int i = 0; i < n; i++) {
      double t = 2 * Math.PI * i / n;
      int a = m.addAtom(6), b = m.addAtom(i == 0 ? 17 : 9);
      m.getAtomCoordinates(a).set(r * Math.cos(t), r * Math.sin(t), 0);
      m.getAtomCoordinates(b)
          .set((r + .7) * Math.cos(t), (r + .7) * Math.sin(t), (w >> i & 1) == 0 ? -1.3 : 1.3);
      m.addBond(a, b);
    }
    for (int i = 0; i < n; i++) m.addBond(i * 2, (i + 1) % n * 2);
    return m;
  }

  static int rev(int n, int w) {
    int a = 0;
    for (int i = 0; i < n; i++) a |= ((w >> i) & 1) << ((n - i) % n);
    return a;
  }

  static String text(int n, int w, int start, int step) {
    StringBuilder s = new StringBuilder();
    for (int i = 0; i < n; i++) {
      int pos = Math.floorMod(start + step * i, n);
      boolean end = i == 0 || i == n - 1;
      boolean tag = (((w >> pos) & 1) == 0) ^ (step < 0) ^ end;
      s.append(tag ? "[C@@H]" : "[C@H]");
      if (end) s.append("1");
      s.append(pos == 0 ? "(Cl)" : "(F)");
    }
    return s.toString();
  }

  // Only a reflection preserves the chlorine and changes the traversal.
  // It swaps the two ring neighbours at every vertex.
  private static int key(int n, int w) {
    return Math.min(w, rev(n, w) ^ ((1 << n) - 1));
  }

  private static String check(StereoMolecule m, int n, int w) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(rev(n, w) == w ? cChiralityMeso + 1 : cChiralityKnownEnantiomer, m.getChirality());
    assertEquals(2 * n, m.getAtoms());
    assertEquals(2 * n, m.getBonds());
    return m.getIDCode();
  }

  @Test
  void partitions() {
    for (int n = 3; n <= 9; n++) {
      var representatives = new HashMap<Integer, String>();
      var codes = new HashSet<String>();
      var meso = new HashSet<String>();
      for (int w = 0; w < 1 << n; w++) {
        var m = build(n, w);
        String id = check(m, n, w);
        String old = representatives.putIfAbsent(key(n, w), id);
        if (old == null) assertTrue(codes.add(id));
        else assertEquals(old, id);
        if (rev(n, w) == w) meso.add(id);
        assertEquals(id, check(new IDCodeParser().getCompactMolecule(id), n, w));
      }
      assertEquals(1 << (n - 1), codes.size());
      assertEquals(1 << (n / 2), meso.size());
    }
  }

  @Test
  void closureOrder() {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    for (int n = 3; n <= 8; n++) {
      for (int w = 0; w < 1 << n; w++) {
        String id = check(build(n, w), n, w);
        for (int step : new int[] {-1, 1}) {
          parser.setRandomSeed(19);
          String smiles = text(n, w, w % n, step);
          assertEquals(id, check(parser.parseMolecule(smiles), n, w), smiles);
        }
      }
    }
  }

  @Test
  void axisParities() {
    for (int n = 3; n <= 9; n++) {
      int fixed = 1 | (n % 2 == 0 ? 1 << (n / 2) : 0);
      for (int w = 0; w < 1 << n; w++) {
        var m = build(n, w);
        m.ensureHelperArrays(cHelperCIP);
        boolean equivalent = (w ^ rev(n, w)) == (((1 << n) - 1) ^ fixed);
        for (int i = 0; i < n; i++) {
          boolean paired = equivalent && ((fixed >> i) & 1) != 0;
          assertEquals(!paired, m.isAtomStereoCenter(2 * i));
          assertEquals(paired, m.isAtomParityPseudo(2 * i));
          int p = m.getAtomParity(2 * i);
          if (paired && n % 2 != 0) assertEquals(cAtomParityNone, p);
          else assertTrue(p == cAtomParity1 || p == cAtomParity2);
        }
        if (equivalent) {
          String id = m.getIDCode();
          assertEquals(id, check(build(n, w ^ fixed), n, w ^ fixed));
          assertEquals(n % 2 != 0, id.equals(check(build(n, w ^ 1), n, w ^ 1)));
        }
      }
    }
  }
}
