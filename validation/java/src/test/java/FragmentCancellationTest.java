import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;

class FragmentCancellationTest {
  private static final boolean PIN = true;

  static StereoMolecule prepared(String s) {
    var m = new SmilesParser().parseMolecule(s);
    ConformerGenerator.addHydrogenAtoms(m);
    m.setHydrogenProtection(true);
    m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
    return m;
  }

  static RigidFragment build(RigidFragmentProvider p, StereoMolecule m) {
    return p.createFragment(m, new int[m.getAllAtoms()], 0);
  }

  @Test
  void emptyPool() {
    for (boolean deadline : new boolean[] {true, false})
      for (boolean optimize : new boolean[] {true, false}) {
        var cache = RigidFragmentCache.createInstance(null);
        var p = new RigidFragmentProvider(123, cache, optimize);
        var seen = new AtomicInteger();
        if (deadline) p.setStopTime(1);
        else
          p.setThreadMaster(
              () -> {
                seen.incrementAndGet();
                return true;
              });
        var m = prepared("C1CCCCCC1");
        int count = m.getAllAtoms();
        if (PIN) {
          var e = assertThrows(NullPointerException.class, () -> build(p, m));
          assertEquals("createFragment", e.getStackTrace()[0].getMethodName());
        } else assertNull(build(p, m));
        if (!deadline) assertTrue(seen.get() > 0);
        assertTrue(cache.isEmpty());
        assertEquals(count, m.getAllAtoms());
        p.setStopTime(0);
        p.setThreadMaster(null);
        assertTrue(build(p, m).getConformerCount() > 0);
      }
  }

  @Test
  void throughGenerator() {
    var g = new ConformerGenerator(123, RigidFragmentCache.createInstance(null), false);
    var m = new SmilesParser().parseMolecule("CCCCC");
    g.setThreadMaster(() -> true);
    if (PIN) assertThrows(NullPointerException.class, () -> g.initializeConformers(m, 1, 8, false));
    else assertFalse(g.initializeConformers(m, 1, 8, false));
  }

  @Test
  void running() {
    var p = new RigidFragmentProvider(123, null, false);
    var calls = new AtomicInteger();
    p.setThreadMaster(
        () -> {
          calls.incrementAndGet();
          return false;
        });
    p.setStopTime(Long.MAX_VALUE);
    var m = prepared("C1CCCCC1");
    var f = build(p, m);
    assertTrue(calls.get() > 0);
    assertTrue(f.getConformerCount() > 0);
    double sum = 0;
    for (int i = 0; i < f.getConformerCount(); i++) sum += f.getConformerLikelihood(i);
    assertEquals(1, sum, 1e-12);
  }
}
