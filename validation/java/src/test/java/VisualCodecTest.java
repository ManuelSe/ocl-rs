import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class VisualCodecTest {
  private static final boolean PIN = true;
  private static final int[] Z = {6, 8, 7, 11};
  private static final double[] X = {0, .9, 2.3, -1}, Y = {0, 1.2, 1.2, 0};

  private static MolDistHistViz sample(int[] order, double height, boolean multi) {
    var m = new Molecule3D();
    int[] ix = new int[4];
    for (int k : order) {
      int id = m.addAtom(Z[k]);
      ix[k] = id;
      m.setAtomX(id, X[k]);
      m.setAtomY(id, Y[k]);
      m.setAtomZ(id, k == 1 ? height : 0);
      if (k == 3) m.setAtomCharge(id, 1);
    }
    m.addBond(ix[0], ix[1], 1);
    m.addBond(ix[1], ix[2], 1);
    m.ensureHelperArrays(Molecule.cHelperRings);
    var v = new MolDistHistViz(2, m);
    for (int k : new int[] {0, 1}) {
      var p = new PPNodeViz();
      p.add(384 + Z[k]);
      p.addIndexOriginalAtom(ix[k]);
      if (multi && k == 1) {
        p.add(391);
        p.addIndexOriginalAtom(ix[2]);
      }
      v.addNode(p);
    }
    byte[] h = new byte[80];
    h[7] = 100;
    v.setDistHist(0, 1, h);
    v.realize();
    v.recalculateCoordPPPoints();
    v.addMandatoryPharmacophorePoint(1);
    return v;
  }

  private static String encode(MolDistHistViz v) {
    return MolDistHistVizEncoder.toStringVizInfoEncoded(v);
  }

  private static MolDistHistViz decode(MolDistHistViz v) {
    String info = encode(v), code = new MolDistHistEncoder().encode(v.getMolDistHist());
    var d = MolDistHistVizEncoder.getInstance().readEncoded(info, code);
    assertEquals(2, d.getNumPPNodes());
    assertArrayEquals(v.getDistHist(0, 1), d.getDistHist(0, 1));
    assertEquals(List.of(1), d.getInevitablePharmacophorePoints());
    assertEquals(3, d.getMolecule().getAllAtoms());
    assertEquals(2, d.getMolecule().getAllBonds());
    return d;
  }

  private static int label(MolDistHistViz graph, int k) {
    int[] ids = graph.getNode(k).getArrayIndexOriginalAtoms();
    assertEquals(1, ids.length);
    return graph.getMolecule().getAtomicNo(ids[0]);
  }

  private static final int[][] PERMS = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
  };

  @Test
  void planarRoundTrip() {
    for (int[] order : PERMS) {
      var src = sample(order, 0, false);
      var d = decode(src);
      assertEquals(6, label(d, 0));
      assertEquals(8, label(d, 1));
      for (int i = 0; i < 2; i++) assertEquals(0, d.getNode(i).getCoordinates().z);
      // Planar IDCodes scale each component by 127 / maxDelta. The 1.45 Å
      // mean length rounds to bin 90 on a logarithmic 0.1–200 Å scale.
      double co = Math.hypot(82, 109), on = 127;
      double mean = .1 * Math.pow(2000, 90.0 / 255);
      assertEquals(
          2 * mean * co / (co + on),
          d.getNode(0).getCoordinates().distance(d.getNode(1).getCoordinates()),
          1e-12);
      assertEquals(6, label(src, 0));
      assertEquals(8, label(src, 1));
    }
    assertNull(encode(new MolDistHistViz()));
  }

  @Test
  void spatialRoundTrip() {
    tetrahedralGeometry();
    for (int[] order : PERMS)
      for (double height : new double[] {.4, -.4})
        for (boolean multi : new boolean[] {false, true}) {
          var src = sample(order, height, multi);
          String[] fields = encode(src).split(" ");
          var parser = new IDCodeParser(false);
          assertTrue(parser.coordinatesAre3D(fields[0], fields[1]));
          var payload = parser.getCompactMolecule(fields[0], fields[1]);
          int c = -1, o = -1;
          for (int i = 0; i < 3; i++) {
            if (payload.getAtomicNo(i) == 6) c = i;
            if (payload.getAtomicNo(i) == 8) o = i;
          }
          assertEquals(height, payload.getAtomZ(o) - payload.getAtomZ(c), .001);
          var d = decode(src);
          var a = d.getNode(0).getCoordinates();
          var b = d.getNode(1).getCoordinates();
          double f = multi ? .5 : 1;
          assertEquals(PIN ? 0 : height * f, b.z - a.z, .001);
          if (!PIN) {
            assertEquals(multi ? 1.6 : .9, b.x - a.x, .001);
            assertEquals(1.2, b.y - a.y, .001);
            assertEquals(height, d.getMolecule().getAtomZ(o) - d.getMolecule().getAtomZ(c), .001);
          }
          assertEquals(height * f, src.getNode(1).getCoordinates().z, 1e-12);
        }
  }

  @Test
  void ionAfterSelectedAtoms() {
    for (int[] order : new int[][] {{0, 1, 2, 3}, {0, 1, 3, 2}}) {
      var src = sample(order, 0, false);
      var d = decode(src);
      assertEquals(6, label(d, 0));
      assertEquals(8, label(d, 1));
      assertEquals(4, src.getMolecule().getAllAtoms());
    }
  }

  @Test
  void prunedIndices() {
    for (int[] order : new int[][] {{3, 0, 1, 2}, {0, 3, 1, 2}}) {
      var src = sample(order, 0, false);
      var d = decode(src);
      assertEquals(PIN && order[0] == 3 ? 8 : 6, label(d, 0));
      assertEquals(PIN ? 7 : 8, label(d, 1));
      assertEquals(6, label(src, 0));
      assertEquals(8, label(src, 1));
      assertEquals(4, src.getMolecule().getAllAtoms());
    }
  }

  private static int[] permutation(int n) {
    List<Integer> p = new ArrayList<>(List.of(0, 1, 2, 3, 4));
    int[] a = new int[5];
    for (int i = 0; i < 5; i++) {
      a[i] = p.remove(n % (5 - i));
      n /= 5 - i;
    }
    return a;
  }

  // I > Br > Cl > F. The signed determinant relative to F is -16
  // for the unreflected model (R) and +16 after reflection (S).
  private static void tetrahedralGeometry() {
    int[] z = {6, 9, 17, 35, 53};
    int[] x = {0, 1, -1, -1, 1}, y = {0, 1, -1, 1, -1}, height = {0, 1, 1, -1, -1};
    for (int k = 0; k < 120; k++)
      for (int mirror : new int[] {-1, 1}) {
        int[] ix = new int[5];
        var m = new Molecule3D();
        for (int i : permutation(k)) {
          int a = m.addAtom(z[i]);
          ix[i] = a;
          m.setAtomX(a, x[i]);
          m.setAtomY(a, y[i]);
          m.setAtomZ(a, height[i] * mirror);
        }
        m.setAtomMass(ix[0], 13);
        for (int i = 1; i < 5; i++) m.addBond(ix[0], ix[i], 1);
        int hand = mirror > 0 ? Molecule.cAtomCIPParityRorM : Molecule.cAtomCIPParitySorP;
        m.ensureHelperArrays(Molecule.cHelperCIP);
        assertEquals(hand, m.getAtomCIPParity(ix[0]));
        var v = new MolDistHistViz(5, m);
        for (int j = 0; j < 5; j++) {
          var p = new PPNodeViz();
          p.add(384 + z[j]);
          p.addIndexOriginalAtom(ix[j]);
          v.addNode(p);
        }
        byte[] hist = new byte[80];
        hist[9] = 100;
        for (int i = 0; i < 5; i++) for (int j = i + 1; j < 5; j++) v.setDistHist(i, j, hist);
        v.realize();
        var r =
            new MolDistHistVizEncoder()
                .readEncoded(
                    MolDistHistVizEncoder.toStringVizInfoEncoded(v),
                    new MolDistHistEncoder().encode(v.getMolDistHist()));
        var mol = r.getMolecule();
        mol.ensureHelperArrays(Molecule.cHelperCIP);
        var c = r.getNode(0).getCoordinates();
        for (int j = 0; j < 5; j++) {
          int a = r.getNode(j).getArrayIndexOriginalAtoms()[0];
          assertEquals(z[j], mol.getAtomicNo(a));
          if (j == 0) {
            assertEquals(13, mol.getAtomMass(a));
            assertEquals(hand, mol.getAtomCIPParity(a));
          }
          var b = r.getNode(j).getCoordinates();
          if (PIN) assertEquals(0, b.z);
          else {
            assertEquals(x[j], b.x - c.x, .001);
            assertEquals(y[j], b.y - c.y, .001);
            assertEquals(mirror * height[j], b.z - c.z, .001);
          }
        }
      }
  }
}
