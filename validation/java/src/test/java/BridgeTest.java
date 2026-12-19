import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.BondAngleSet;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class BridgeTest {
  static final String PARENT = "C1C2CC1C2";

  static int missingAngles() {
    var m = new SmilesParser().parseMolecule(PARENT);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperRings);
    var angles = new BondAngleSet(m, null);
    int missing = 0, pairs = 0;
    for (int a = 0; a < m.getAtoms(); a++) {
      assertEquals(4, m.getAllConnAtoms(a));
      for (int i = 1; i < 4; i++)
        for (int j = 0; j < i; j++) {
          float angle = angles.getConnAngle(a, i, j);
          assertTrue(angle >= 0 && angle < Math.PI);
          assertEquals(angle, angles.getAngle(a, m.getConnAtom(a, i), m.getConnAtom(a, j)));
          if (angle == 0) missing++;
          pairs++;
        }
    }
    assertEquals(30, pairs);
    return missing;
  }

  static List<Double> distances(long seed) {
    var m = new SmilesParser().parseMolecule(PARENT);
    var gen = new ConformerGenerator(seed, null, false);
    assertTrue(gen.initializeConformers(m, ConformerGenerator.STRATEGY_LIKELY_RANDOM, 400, false));
    List<Double> values = new ArrayList<>();
    for (int n = 0; n < 10; n++) {
      var c = gen.getNextConformer();
      if (c == null) break;
      assertEquals(3, m.getConnAtoms(1));
      assertEquals(3, m.getConnAtoms(3));
      double d = c.getCoordinates(1).distance(c.getCoordinates(3));
      assertTrue(Double.isFinite(d) && d > 0);
      values.add(d);
    }
    assertFalse(values.isEmpty());
    return values;
  }

  static Map<String, Object> measure(boolean broken) {
    Map<String, Object> data = new LinkedHashMap<>();
    int missing = missingAngles();
    assertEquals(broken ? 5 : 0, missing);
    data.put("zeroAngles", missing);
    for (long seed : new long[] {1, 42, 123}) {
      var d = distances(seed);
      for (double v : d) assertTrue(broken ? v < 1.4 : v > 1.5 && v < 3.2, "bridge distance " + v);
      data.put("angstromsSeed" + seed, d);
    }
    return data;
  }

  @Test
  void unminimizedBridgeheads() {
    assertEquals(measure(false), measure(false));
  }

  public static void main(String[] args) throws Exception {
    for (Class<?> type :
        new Class<?>[] {BondAngleSet.class, ConformerGenerator.class, StereoMolecule.class})
      assertEquals(
          Path.of(args[1]).toRealPath(),
          Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath());
    System.out.println(
        Runner.JSON.toJson(measure(args[0].equals("4a8ecf04f5d05ea4ecd04726c86faf3377ad68fa"))));
  }
}
