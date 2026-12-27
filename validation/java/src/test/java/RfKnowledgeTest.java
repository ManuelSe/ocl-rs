import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openmolecules.chem.interaction.rf.RFKnowledgeBase;
import org.openmolecules.chem.interaction.rf.RFKnowledgeBase.RFDetail;

class RfKnowledgeTest {
  @TempDir Path temp;
  @Test
  void packagedInventory() {
    var kb = RFKnowledgeBase.getInstance();
    assertSame(kb, RFKnowledgeBase.getInstance());
    var keys = kb.getInteractionKeySet();
    assertEquals(3482, keys.size());
    for (int key : keys) {
      int ligand = RFKnowledgeBase.getLigandType(key);
      int protein = RFKnowledgeBase.getProteinType(key);
      assertEquals(key / 65536, protein);
      assertEquals(key % 65536, ligand);
      var entry = kb.getInteractionDetail(key);
      double left = entry.getRFL2P(), right = entry.getRFP2L();
      assertTrue(left > 0 && right > 0 && Double.isFinite(left + right));
      double value = kb.getRawRFValue(ligand, protein);
      assertEquals(Math.sqrt(left * right), value, 4e-8 * value);
      assertEquals(Math.sqrt((float) (left * right)), value);
      assertEquals(value, entry.getRF());
      assertEquals(entry.getUncertainty(), kb.getRawUncertainty(ligand, protein));
      assertTrue(entry.getUncertainty() >= 0 && Double.isFinite(entry.getUncertainty()));
    }
    for (int type = 0; type <= 12; type++) {
      assertEquals(type >= 2, kb.getDensityMap(type, true) != null);
      assertEquals(
          Set.of(3, 4, 5, 8, 9, 10, 11).contains(type), kb.getDensityMap(type, false) != null);
    }
  }

  @Test
  void localRoundTrip() {
    var original = RFKnowledgeBase.createEmptyInstance();
    int ligand = 190, protein = 16, key = 65536 * protein + ligand;
    assertTrue(original.getInteractionKeySet().isEmpty());
    assertTrue(Double.isNaN(original.getRawRFValue(ligand, protein)));
    assertTrue(Double.isNaN(original.getRawUncertainty(ligand, protein)));
    original.addRFValue(key, new RFDetail(1, 1, 0));
    original.addRFValue(key, new RFDetail(4, 9, .125f));
    assertEquals(Set.of(key), original.getInteractionKeySet());
    var density = new byte[2][36][36];
    for (var row : density[0]) Arrays.fill(row, (byte) 10);
    for (var row : density[1]) Arrays.fill(row, (byte) 240);
    original.setLigandGeometryDensities(4, density, new double[] {0, .5}, new double[] {2, 24});
    original.setProteinGeometryDensities(4, density, new double[] {0, .5}, new double[] {5, 12});
    String file = temp.resolve("synthetic.bin").toString();
    assertTrue(original.save(file));
    var copy = RFKnowledgeBase.load(file);
    assertNotSame(original, copy);
    original.addRFValue(key, new RFDetail(1, 1, 1));
    density[0][0][0] = 0;
    assertEquals(6, copy.getRawRFValue(ligand, protein));
    assertEquals(.125, copy.getRawUncertainty(ligand, protein));
    assertTrue(Double.isNaN(copy.getRawRFValue(protein, ligand)));
    assertEquals(4, copy.getInteractionDetail(key).getRFL2P());
    assertEquals(9, copy.getInteractionDetail(key).getRFP2L());
    assertEquals(7.5, copy.getDensityMap(4, true).getDensity(0, 0, .25));
    assertEquals(11, copy.getDensityMap(4, false).getDensity(0, 0, .25));
    assertNull(copy.getDensityMap(1, true));
    var missing = RFKnowledgeBase.load(temp.resolve("absent.bin").toString());
    assertTrue(missing.getInteractionKeySet().isEmpty());
  }
}
