import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.coords.CoordinateInventor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.coords.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CoordinateTemplateTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-10;

  private static StereoMolecule read(String text) throws Exception {
    var m = new StereoMolecule();
    var p = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    p.setRandomSeed(913);
    p.parse(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static long[] fingerprint(StereoMolecule m) {
    return new SSSearcherWithIndex().createLongIndex(m);
  }

  private static InventorTemplate template(String text, boolean fixed, boolean index)
      throws Exception {
    var m = read(text);
    m.setFragment(true);
    if (text.contains("=")) m.setBondQueryFeature(1, cBondQFMatchStereo, true);
    m.ensureHelperArrays(cHelperCIP);
    return new InventorTemplate(m, index ? fingerprint(m) : null, fixed);
  }

  private static StereoMolecule draw(CoordinateInventor ci, String text, boolean index,
      boolean... expectedMask) throws Exception {
    var mol = read(text);
    String identity = mol.getIDCode();
    if (index) ci.invent(mol, fingerprint(mol));
    else ci.invent(mol);
    assertArrayEquals(expectedMask, ci.getCustomTemplateAtomMask(), text);
    for (int i = 0; i < mol.getAllAtoms(); i++) {
      assertTrue(Double.isFinite(mol.getAtomX(i)) && Double.isFinite(mol.getAtomY(i)));
      assertEquals(0, mol.getAtomZ(i));
      assertFalse(mol.isMarkedAtom(i));
    }
    mol.invalidateHelperArrays(cHelperBitsStereo);
    mol.ensureHelperArrays(cHelperCIP);
    assertEquals(identity, mol.getIDCode(), text);
    return mol;
  }

  private static double distance(StereoMolecule m, int i, int j) {
    return Math.hypot(m.getAtomX(i) - m.getAtomX(j), m.getAtomY(i) - m.getAtomY(j));
  }

  @Test
  void normalizationAndPlacement() throws Exception {
    for (boolean fixed : new boolean[]{false, true})
      for (boolean index : new boolean[]{false, true})
        for (double scale : new double[]{0.25, 1, 7}) {
          var m = read("NCO");
          m.setFragment(true);
          for (int i = 0; i < 3; i++) {
            m.setAtomX(i, (i == 0 ? 1 : 4) * scale);
            m.setAtomY(i, (i == 2 ? 6 : 2) * scale);
          }
          long[] ffp = index ? fingerprint(m) : null;
          var t = new InventorTemplate(m, ffp, fixed);
          t.normalizeCoordinates();
          assertEquals(fixed, t.keepAbsoluteOrientation());
          assertSame(m, t.getFragment());
          assertSame(ffp, t.getFFP());
          // A 3-4-5 triangle whose two bonds have average length 3.5 before scaling.
          for (int i = 0; i < 3; i++) {
            assertEquals((i == 0 ? 1 : 4) / 3.5, t.getNormalizedAtomX(i), EPS);
            assertEquals((i == 2 ? 6 : 2) / 3.5, t.getNormalizedAtomY(i), EPS);
          }
          var ci = new CoordinateInventor(MODE_SKIP_DEFAULT_TEMPLATES);
          ci.setRandomSeed(156);
          ci.setCustomTemplateList(List.of(t));
          for (boolean reverse : new boolean[]{false, true}) {
            var mol = reverse ? draw(ci, "COCN", index, false, true, true, true)
                              : draw(ci, "NCOC", index, true, true, true, false);
            int n = reverse ? 3 : 0, c = reverse ? 2 : 1, o = reverse ? 1 : 2;
            assertEquals(3 / 3.5, distance(mol, n, c), EPS);
            assertEquals(4 / 3.5, distance(mol, c, o), EPS);
            assertEquals(5 / 3.5, distance(mol, n, o), EPS);
            if (fixed) {
              assertEquals(3 / 3.5, mol.getAtomX(c) - mol.getAtomX(n), EPS);
              assertEquals(4 / 3.5, mol.getAtomY(o) - mol.getAtomY(c), EPS);
            }
          }
          assertEquals(3 * scale, distance(m, 0, 1), EPS);
          assertEquals(4 * scale, distance(m, 1, 2), EPS);
        }
  }

  @Test
  void firstOverlappingMatch() throws Exception {
    for (boolean index : new boolean[]{false, true}) {
      var a = template("NCO", false, index);
      var b = template("COC", false, index);
      var ci = new CoordinateInventor();
      ci.setRandomSeed(47);
      assertNull(ci.getCustomTemplateAtomMask());
      ci.setCustomTemplateList(List.of(a, b));
      draw(ci, "NCOC", index, true, true, true, false);
      ci.setCustomTemplateList(List.of(b, a));
      draw(ci, "NCOC", index, false, true, true, true);
      // One shared oxygen permits both NCO matches.
      draw(ci, "NCOCN", index, false, true, true, true, false);
      ci.setCustomTemplateList(List.of(a));
      draw(ci, "NCOCN", index, true, true, true, true, true);
      draw(ci, "NC", index, false, false);
      ci.setCustomTemplateList(List.of());
      draw(ci, "NCO", index, false, false, false);
    }
  }

  private static double side(StereoMolecule m, int i) {
    return (m.getAtomX(2) - m.getAtomX(1)) * (m.getAtomY(i) - m.getAtomY(1))
        - (m.getAtomY(2) - m.getAtomY(1)) * (m.getAtomX(i) - m.getAtomX(1));
  }

  @Test
  void doubleBondStereo() throws Exception {
    for (boolean index : new boolean[]{false, true})
      for (boolean fixed : new boolean[]{false, true})
        for (boolean templateE : new boolean[]{false, true}) {
          var ci = new CoordinateInventor();
          ci.setRandomSeed(27);
          ci.setCustomTemplateList(List.of(template(templateE ? "F/C=C/Cl" : "F/C=C\\Cl",
              fixed, index)));
          for (boolean reverse : new boolean[]{false, true})
            for (boolean e : new boolean[]{false, true}) {
              String text = (reverse ? "Cl" : "F") + "/C=C" + (e ? "/" : "\\")
                  + (reverse ? "F" : "Cl");
              boolean found = e == templateE;
              var m = draw(ci, text, index, found, found, found, found);
              double cross = side(m, 0) * side(m, 3);
              assertTrue(e ? cross < -EPS : cross > EPS);
              assertEquals(e ? cBondParityEor1 : cBondParityZor2, m.getBondParity(1));
            }
        }
  }

  @Test
  void tetrahedralStereo() throws Exception {
    for (boolean index : new boolean[]{false, true})
      for (boolean fixed : new boolean[]{false, true}) {
        var ci = new CoordinateInventor();
        ci.setCustomTemplateList(List.of(template("CO", fixed, index)));
        for (int seed = 0; seed < 8; seed++)
          for (boolean r : new boolean[]{false, true}) {
            ci.setRandomSeed(seed);
            var m = draw(ci, r ? "F[C@](Cl)(Br)CO" : "F[C@@](Cl)(Br)CO", index,
                false, false, false, false, true, true);
            assertEquals(r ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(1));
          }
      }
  }

  private static final class InterruptedTemplate extends InventorTemplate {
    InterruptedTemplate(StereoMolecule query) {
      super(query, null, true);
    }

    @Override
    public double getNormalizedAtomX(int atom) {
      if (atom == 1) throw new IllegalStateException("interrupted template");
      return super.getNormalizedAtomX(atom);
    }
  }

  @Test
  void callerMarkers() throws Exception {
    for (boolean index : new boolean[]{false, true})
      for (boolean fixed : new boolean[]{false, true})
        for (int mode : new int[]{MODE_DEFAULT, MODE_SKIP_DEFAULT_TEMPLATES,
            MODE_KEEP_MARKED_ATOM_COORDS, MODE_PREFER_MARKED_ATOM_COORDS})
          for (int marked = 0; marked < 3; marked++) {
            var ci = new CoordinateInventor(mode);
            ci.setCustomTemplateList(List.of(template("CO", fixed, index)));
            for (int step = 0; step < 3; step++) {
              boolean matched = step == 1;
              var m = read(matched ? "NCO" : "NCC");
              m.setAtomMarker(marked, true);
              ci.setRandomSeed(45);
              if (index) ci.invent(m, fingerprint(m));
              else ci.invent(m);
              assertArrayEquals(new boolean[]{false, matched, matched}, ci.getCustomTemplateAtomMask());
              for (int i = 0; i < 3; i++)
                assertEquals(i == marked && (!PIN || step == 0), m.isMarkedAtom(i));
            }
          }
    var ci = new CoordinateInventor(MODE_SKIP_DEFAULT_TEMPLATES);
    var t = template("CO", true, false);
    ci.setCustomTemplateList(List.of(new InterruptedTemplate(t.getFragment())));
    var m = read("NCO");
    m.setAtomMarker(0, true);
    var error = assertThrows(IllegalStateException.class, () -> ci.invent(m));
    assertEquals("interrupted template", error.getMessage());
    assertTrue(m.isMarkedAtom(0));
    assertEquals(PIN, m.isMarkedAtom(1));
    assertEquals(PIN, m.isMarkedAtom(2));
    ci.setCustomTemplateList(List.of(t));
    draw(ci, "NCO", false, false, true, true);
  }

  @Test
  void markedCore() throws Exception {
    for (int mode : new int[]{MODE_KEEP_MARKED_ATOM_COORDS, MODE_PREFER_MARKED_ATOM_COORDS})
      for (double scale : new double[]{0.5, 1, 8}) {
        var m = read("NCOC");
        for (int i = 0; i < 3; i++) {
          m.setAtomMarker(i, true);
          m.setAtomX(i, i == 0 ? -3 * scale : 0);
          m.setAtomY(i, i == 2 ? 4 * scale : 0);
        }
        var ci = new CoordinateInventor(mode);
        ci.setCustomTemplateList(List.of(template("CCl", true, false)));
        ci.invent(m);
        assertArrayEquals(new boolean[4], ci.getCustomTemplateAtomMask());
        assertEquals(3 / 3.5, m.getAtomX(1) - m.getAtomX(0), EPS);
        assertEquals(4 / 3.5, m.getAtomY(2) - m.getAtomY(1), EPS);
        for (int i = 0; i < 4; i++) assertEquals(i < 3, m.isMarkedAtom(i));
      }
  }

  private static final class Piece extends InventorFragment {
    Piece(double[][] points) {
      super(new StereoMolecule(), points.length, false);
      for (int i = 0; i < points.length; i++) {
        mGlobalAtom[i] = i;
        mAtomX[i] = points[i][0];
        mAtomY[i] = points[i][1];
      }
    }

    void rigid(double[][] original, boolean stationary) {
      for (int i = 0; i < original.length; i++) {
        if (stationary) {
          assertEquals(original[i][0], getAtomX(i), EPS);
          assertEquals(original[i][1], getAtomY(i), EPS);
        }
        for (int j = 0; j < i; j++)
          assertEquals(Math.hypot(original[i][0] - original[j][0], original[i][1] - original[j][1]),
              Math.hypot(getAtomX(i) - getAtomX(j), getAtomY(i) - getAtomY(j)), EPS);
      }
      double area = (getAtomX(1)-getAtomX(0)) * (getAtomY(2)-getAtomY(0))
          - (getAtomX(2)-getAtomX(0)) * (getAtomY(1)-getAtomY(0));
      assertEquals((original[1][0]-original[0][0]) * (original[2][1]-original[0][1])
          - (original[2][0]-original[0][0]) * (original[1][1]-original[0][1]), area, EPS);
    }

    void separation(Piece other, double minimum) {
      for (int i = 0; i < size(); i++)
        for (int j = 0; j < other.size(); j++)
          assertTrue(Math.hypot(getAtomX(i)-other.getAtomX(j), getAtomY(i)-other.getAtomY(j))
              >= minimum-EPS);
    }
  }

  @Test
  void fragmentPlacement() {
    double[][] left = {{2,3}, {4,3}, {3,5}};
    double[][] right = {{-5,-1}, {-5,1}, {-6,0}, {-4,0}};
    for (int mode = 0; mode < 3; mode++)
      for (boolean keep : new boolean[]{true, false})
        for (double gap : new double[]{0.5, 1, JOIN_DISTANCE_UNCHARGED_FRAGMENTS, 3}) {
          var a = new Piece(left);
          var b = new Piece(right);
          var pair = mode == 0 ? new FragmentAssociation(a,b) : new FragmentAssociation(a,b,1,2);
          if (mode == 2) pair.add(2,3);
          assertSame(a, pair.getFragment(0));
          assertSame(b, pair.getFragment(1));
          assertEquals(12, pair.getPriority());
          pair.arrange(gap, keep);
          a.rigid(left, keep);
          b.rigid(right, false);
          a.separation(b, gap);
        }
  }
}
