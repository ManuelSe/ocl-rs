import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;
import org.openmolecules.chem.conf.so.SelfOrganizedConformer;

class RigidArchiveTest {
  @Test
  void packagedKeys() throws Exception {
    var expected = new HashSet<String>();
    int poses = 0;
    try (var zip =
        new ZipInputStream(
            RigidFragmentCache.class.getResourceAsStream("/resources/defaultRigidFragments.zip"))) {
      assertNotNull(zip.getNextEntry());
      var lines = new BufferedReader(new InputStreamReader(zip, StandardCharsets.UTF_8));
      for (String key; (key = lines.readLine()) != null; ) {
        assertTrue(expected.add(key));
        int count = Integer.parseInt(lines.readLine());
        assertTrue(count > 0);
        poses += count;
        for (int i = 0; i < count; i++) assertFalse(lines.readLine().isEmpty());
        for (int i = 0; i < count; i++) {
          double weight = Double.parseDouble(lines.readLine());
          assertTrue(weight >= 0 && weight <= 1);
        }
      }
      assertNull(zip.getNextEntry());
    }
    assertEquals(23664, expected.size());
    assertEquals(30814, poses);
    var cache = RigidFragmentCache.createInstance(null);
    assertNotSame(cache, RigidFragmentCache.getDefaultInstance());
    assertSame(RigidFragmentCache.getDefaultInstance(), RigidFragmentCache.getDefaultInstance());
    cache.loadDefaultCache();
    assertEquals(expected, cache.keySet());
    String id = expected.iterator().next();
    var first = cache.get(id);
    cache.loadDefaultCache();
    assertSame(first, cache.get(id));
  }

  @Test
  void entryOrder() {
    var payload = new Coordinates[][] {{new Coordinates(1, 2, 3)}};
    var a = new RigidFragmentCache.CacheEntry(payload, new double[] {1});
    var b = new RigidFragmentCache.CacheEntry(payload, new double[] {1});
    var cache = RigidFragmentCache.createInstance(null);
    cache.put("first", a);
    assertEquals(0, a.compareTo(b));
    b.incrementHitCount();
    assertTrue(a.compareTo(b) < 0);
    assertNull(cache.get("absent"));
    assertTrue(b.compareTo(a) > 0);
    assertSame(a, cache.get("first"));
    assertEquals(0, b.compareTo(a));
  }

  @Test
  void sparseRules() {
    var m = new SmilesParser().parseMolecule("CCCCCC");
    var g = new ConformerGenerator(123, RigidFragmentCache.createInstance(null), false);
    assertTrue(g.initializeConformers(m, 1, 40, false));
    var strategy =
        new TorsionSetStrategy(g) {
          public TorsionSet createTorsionSet(TorsionSet previous) {
            return null;
          }
        };
    assertEquals(27, strategy.getPermutationCount());
    var encoder = strategy.getTorsionSetEncoder();
    for (int t = 0; t < 27; t++) {
      int[] value = {t % 3, t / 3 % 3, t / 9};
      for (int subset = 0; subset < 8; subset++) {
        int[] indices = new int[Integer.bitCount(subset)];
        long bits = 0, selection = 0;
        int length = 0;
        for (int i = 2; i >= 0; i--)
          if ((subset & (1 << i)) != 0) {
            indices[length++] = i;
            bits += value[i] * (1L << (2 * i));
            selection += 3L << (2 * i);
          }
        long[] mask = {0}, data = {0};
        encoder.encodeRule(value, indices, mask, data);
        assertEquals(bits, data[0]);
        assertEquals(selection, mask[0]);
        var rule = new TorsionSetEliminationRule(value, indices, 3, encoder);
        for (int i = 0; i < 3; i++)
          assertEquals((subset & (1 << i)) != 0, encoder.isMaskSet(rule, i));
      }
    }
  }

  @Test
  void detachedCoordinates() {
    var m = new SmilesParser().parseMolecule("C.O");
    var f = new SelfOrganizedConformer(m);
    f.setCoordinates(0, new Coordinates(1, 2, 3));
    f.setCoordinates(1, new Coordinates(-1, -2, -3));
    RigidFragment[] fragments = new RigidFragment[2];
    for (int i = 0; i < 2; i++) {
      fragments[i] =
          new RigidFragment(
              1,
              new int[] {i},
              new int[] {1, 0},
              new int[] {i},
              new int[] {0, 0},
              new SelfOrganizedConformer[] {f},
              new double[] {1});
    }
    var base =
        new BaseConformer(m, fragments, new RotatableBond[0], new int[] {0, 0}, new Random(123));
    for (int i = 0; i < 2; i++)
      assertEquals(0, base.getCoordinates(i).distance(f.getCoordinates(1 - i)));
  }
}
