import static com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.docking.receptorpharmacophore.NegativeReceptorImage;
import com.actelion.research.chem.phesa.pharmacophore.pp.SimplePharmacophorePoint;
import org.junit.jupiter.api.Test;

class PolarImageTest {
  private enum Site { NONE, NITRILE, NH }

  private record Frame(int axis, int sign, Coordinates origin) {
    int atom(StereoMolecule m, int element, double x, double y, double z) {
      int index = m.addAtom(element);
      double[] a = {x, y, z, x, y};
      m.getAtomCoordinates(index).set(origin.x + a[axis], origin.y + a[axis+1], origin.z + a[axis+2]);
      return index;
    }

    StereoMolecule receptor(Site site, boolean enclosed) {
      var m = new StereoMolecule();
      if (enclosed) {
        for (int i = -2; i <= 2; i++)
          for (int j = -2; j <= 2; j++)
            for (int k = -2; k <= 2; k++) {
              if (Math.max(Math.max(Math.abs(i), Math.abs(j)), Math.abs(k)) != 2) continue;
              if (i == 2 * sign && j == 0 && k == 0) continue;
              atom(m, 6, i * 2, j * 2, k * 2);
            }
      }
      // Pad both extremes to isolate the polar probe from docking-016.
      atom(m, 6, 6, 6, 6);
      atom(m, 6, -6, -6, -6);
      if (site == Site.NITRILE) {
        int c = atom(m, 6, 4 * sign, 0, 0);
        int n = atom(m, 7, 2.8 * sign, 0, 0);
        int bond = m.addBond(c, n, Molecule.cBondTypeTriple);
        assertEquals(3, m.getBondOrder(bond));
      } else if (site == Site.NH) {
        int n = atom(m, 7, 2.8 * sign, 0, 0);
        int h = atom(m, 1, 1.8 * sign, 0, 0);
        m.addBond(n, h, Molecule.cBondTypeSingle);
      }
      m.ensureHelperArrays(Molecule.cHelperCIP);
      return m;
    }

    int verify(Site site, boolean enclosed) {
      var ligand = new StereoMolecule();
      atom(ligand, 6, 0, 0, 0);
      ligand.ensureHelperArrays(Molecule.cHelperCIP);
      var image = new NegativeReceptorImage(ligand, receptor(site, enclosed), .25, new Coordinates(5,5,5));
      var volume = image.calculate();
      // The 3 x 3 x 3 probe cube has a maximum diameter of sqrt(3)/2 angstrom.
      // Every pair of its centroids is closer than the 1.5 angstrom separation.
      for (int i = 19; i <= 21; i++)
        for (int j = 19; j <= 21; j++)
          for (int k = 19; k <= 21; k++)
            assertEquals(enclosed, image.getBuriedness(new int[]{i, j, k}));
      var points = volume.getPPGaussians();
      if (!enclosed || site == Site.NONE) {
        assertTrue(points.isEmpty());
        return -1;
      }
      assertEquals(1, points.size());
      var gaussian = points.get(0);
      var point = assertInstanceOf(SimplePharmacophorePoint.class, gaussian.getPharmacophorePoint());
      assertEquals(0, gaussian.getAtomId());
      assertEquals(0, gaussian.getCenter().distance(origin));
      assertEquals(0, point.getCenter().distance(origin));
      return point.getFunctionalityIndex();
    }
  }

  @Test
  void complementarySites() {
    for (int axis = 0; axis < 3; axis++)
      for (int sign : new int[]{1, -1}) {
        var frame = new Frame(axis, sign, sign == 1 ? new Coordinates() : new Coordinates(1.25, -1.5, 2.5));
        assertEquals(DONOR.getIndex(), frame.verify(Site.NITRILE, true));
        assertEquals(ACCEPTOR.getIndex(), frame.verify(Site.NH, true));
      }
  }

  @Test
  void controls() {
    var frame = new Frame(0, 1, new Coordinates());
    frame.verify(Site.NONE, true);
    frame.verify(Site.NITRILE, false);
    frame.verify(Site.NH, false);
  }
}
