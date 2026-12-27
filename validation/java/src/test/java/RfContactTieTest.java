import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.interaction.AtomClassifier;
import org.openmolecules.chem.interaction.InteractionAtomClassifier;
import org.openmolecules.chem.interaction.rf.*;

class RfContactTieTest {
  // docking-004
  private static final boolean PIN = true;

  private static StereoMolecule waters(double[]... xyz) {
    var m =
        new SmilesParser().parseMolecule(String.join(".", Collections.nCopies(xyz.length, "O")));
    m.ensureHelperArrays(Molecule.cHelperRings);
    for (int i = 0; i < xyz.length; i++)
      m.getAtomCoordinates(i).set(xyz[i][0], xyz[i][1], xyz[i][2]);
    return m;
  }

  private static final double[] ORIGIN = {0, 0, 0};

  @Test
  void sameDistance() {
    var ligand = waters(ORIGIN);
    for (double d : new double[] {2.9, 3, 3.2}) {
      for (int sign : new int[] {1, -1}) {
        var protein =
            waters(
                new double[] {sign * d, 0, 0},
                new double[] {-sign * d, 0, 0},
                new double[] {0, 0, d});
        var all = new RFInteractionList(ligand, protein, false);
        assertEquals(PIN ? 1 : 3, all.size());
        for (int i = 0; i < all.size(); i++) {
          var contact = all.get(i);
          assertEquals(0, contact.getLAtom());
          assertEquals(i, contact.getPAtom());
          assertEquals(d, contact.getDistance(), 1e-14);
          assertEquals(d - 3, contact.getRelDistance(), 1e-14);
        }
        var one = new RFInteractionList(ligand, protein, true);
        assertEquals(1, one.size());
        assertEquals(0, one.get(0).getPAtom());
        assertEquals(3, new RFInteractionList(protein, ligand, false).size());
      }
    }
  }

  @Test
  void cutoffAndVisibility() {
    var ligand = waters(ORIGIN);
    var protein = waters(new double[] {3.201, 0, 0}, new double[] {-3.2, 0, 0});
    var all = new RFInteractionList(ligand, protein, false);
    assertEquals(2, all.size());
    assertEquals(0, all.get(0).getPAtom());
    assertEquals(1, all.get(1).getPAtom());
    var nearest = new RFInteractionList(ligand, protein, true);
    assertEquals(1, nearest.size());
    assertEquals(1, nearest.get(0).getPAtom());
    // Synthetic collinear blocker inside the gap to the more distant water.
    protein.getAtomCoordinates(1).set(2, 0, 0);
    var visible = new RFInteractionList(ligand, protein, false);
    assertEquals(1, visible.size());
    assertEquals(1, visible.get(0).getPAtom());
    for (double d : new double[] {Math.nextDown(3.5), 3.5, Math.nextUp(3.5)}) {
      var list = new RFInteractionList(ligand, waters(new double[] {d, 0, 0}), false);
      assertEquals(d < 3.5 ? 1 : 0, list.size());
    }
  }

  @Test
  void contactMetadata() {
    var ligand = waters(ORIGIN);
    var protein = waters(new double[] {0, 0, 3.25});
    var site = new RFInteractionList(ligand, protein, false).get(0);
    assertEquals(3.25, site.getDistance());
    assertEquals(.25, site.getRelDistance());
    assertEquals(1, site.getP2LGeometryType());
    assertEquals(1, site.getL2PGeometryType());
    assertEquals("n0", site.getP2LGeometryName());
    assertEquals("n0", site.getL2PGeometryName());
    assertEquals(0, site.getP2LAngle());
    assertEquals(0, site.getL2PAngle());
    assertEquals(0, site.getP2LTorsion());
    assertEquals(0, site.getL2PTorsion());
    var lc = new RFLigandAtomClassifier();
    var pc = new RFProteinAtomClassifier();
    assertEquals("O_water", lc.getAtomTypeName(site.getLType()));
    assertEquals("Water", pc.getAtomTypeName(site.getPType()));
    assertEquals(8, pc.getContactAtomicNoFromType(site.getPType()));
    assertEquals(site.getLType(), lc.getAtomTypeIndex("O_water"));
    assertEquals(site.getPType(), pc.getAtomTypeIndex("Water"));
    AtomClassifier base = RFLigandAtomClassifier.getDefaultInstance();
    InteractionAtomClassifier api = RFProteinAtomClassifier.getDefaultInstance();
    assertArrayEquals(new int[] {site.getLType()}, base.classifyAtoms(ligand));
    assertArrayEquals(new int[] {site.getPType()}, api.classifyAtoms(protein));
    assertEquals("Water", api.getAtomTypeName(site.getPType()));
    assertEquals(AtomClassifier.TYPE_UNKNOWN, base.getAtomTypeIndex(null));
    assertEquals(AtomClassifier.TYPE_UNKNOWN, pc.getAtomTypeIndex("?"));
  }
}
