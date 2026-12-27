import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ConformerIndexTest {
  private static final boolean PIN = true;
  private static final int CAP = 32;
  private static final int STRATEGY = ConformerGenerator.STRATEGY_LIKELY_RANDOM;
  private static final long SEED = 12345;

  private static StereoMolecule molecule(String s) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(13);
    StereoMolecule m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  // Walk terminal C-C-C-C in butane or O=C-C-C in propanamide.
  // Project the terminal arms onto the plane perpendicular to the central bond.
  private static double angle(Conformer c, int terminal) {
    StereoMolecule m = c.getMolecule();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int a = -1;
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.getAtomicNo(i) == terminal && m.getConnAtoms(i) == 1) {
        a = i;
        break;
      }
    assertTrue(a >= 0);
    int b = m.getConnAtom(a, 0), d = -1;
    for (int i = 0; i < m.getConnAtoms(b); i++) {
      int j = m.getConnAtom(b, i);
      if (j != a && m.getAtomicNo(j) == 6) d = j;
    }
    assertTrue(d >= 0);
    assertEquals(2, m.getConnAtoms(d));
    int e = m.getConnAtom(d, 0) == b ? m.getConnAtom(d, 1) : m.getConnAtom(d, 0);
    assertEquals(6, m.getAtomicNo(e));
    Coordinates axis = c.getCoordinates(d).subC(c.getCoordinates(b)).unitC();
    Coordinates x = c.getCoordinates(a).subC(c.getCoordinates(b));
    Coordinates y = c.getCoordinates(e).subC(c.getCoordinates(d));
    double theta = Math.atan2(axis.dot(y.cross(x)), x.dot(y) - x.dot(axis) * y.dot(axis));
    return theta < 0 ? theta + 2 * Math.PI : theta;
  }

  // One full-turn rotor. Its shorter side contains two heavy atoms.
  private static double error(Conformer c, int terminal) {
    TorsionDescriptor expected =
        new TorsionDescriptor(
            new float[] {(float) angle(c, terminal)},
            new float[] {(float) (2 * Math.PI)},
            new float[] {4f / c.getMolecule().getAtoms()});
    return expected.getDissimilarity(c.getTorsionDescriptor());
  }

  @Test
  void centralBond() {
    for (boolean minimize : new boolean[] {false, true}) {
      ConformerSet set =
          new ConformerSetGenerator(CAP, STRATEGY, minimize, SEED)
              .generateConformerSet(molecule("CCCC"));
      assertFalse(set.isEmpty());
      for (Conformer c : set) {
        if (PIN) assertTrue(error(c, 6) > 0.2);
        else assertEquals(0, error(c, 6), 2e-7);
      }
    }
  }

  @Test
  void canonicalControl() {
    for (String s : new String[] {"CCCC", "CCC(=O)N"}) {
      StereoMolecule canonical = new Canonizer(molecule(s)).getCanMolecule(true);
      ConformerSet set = new ConformerSetGenerator(CAP).generateConformerSet(canonical);
      assertFalse(set.isEmpty());
      for (Conformer c : set) assertEquals(0, error(c, s.equals("CCCC") ? 6 : 8), 2e-7);
    }
  }

  @Test
  void separatedTorsions() {
    // Inspect the generator stream before ConformerSet deduplication. Keep the
    // first angle outside every accepted 7.5 degree window, weighted by 4/5.
    ConformerSetGenerator sets = new ConformerSetGenerator(CAP);
    ConformerGenerator raw = new ConformerGenerator(SEED, false);
    StereoMolecule canonical = new Canonizer(molecule("CCC(=O)N")).getCanMolecule(true);
    assertTrue(raw.initializeConformers(canonical, STRATEGY, (int) (1000 * Math.sqrt(CAP)), false));
    List<Double> kept = new ArrayList<>();
    for (int i = 0; i < CAP; i++) {
      Conformer c = raw.getNextConformer();
      if (c == null) break;
      double t = angle(c, 8);
      boolean repeated = false;
      for (double old : kept) {
        double difference = Math.abs(Math.IEEEremainder(t - old, 2 * Math.PI));
        if (difference * 0.8 <= Math.toRadians(7.5)) repeated = true;
      }
      if (!repeated) kept.add(t);
    }
    assertTrue(kept.size() > 1);
    ConformerSet set = sets.generateConformerSet(molecule("CCC(=O)N"));
    assertEquals(PIN ? 1 : kept.size(), set.size());
    for (int i = 0; i < set.size(); i++)
      assertEquals(0, Math.IEEEremainder(kept.get(i) - angle(set.get(i), 8), 2 * Math.PI), 1e-10);
  }

  @Test
  void atomAndBondOrder() {
    ConformerSetGenerator sets = new ConformerSetGenerator(CAP);
    int wrong = 0, collapsed = 0, rows = 0;
    for (String s : new String[] {"CCCC", "CCC(=O)N"}) {
      StereoMolecule source = molecule(s);
      int n = source.getAtoms(), count = n == 4 ? 24 : 120;
      for (int i = 0; i < count; i++)
        for (int reverse = 0; reverse < 2; reverse++) {
          StereoMolecule m = new StereoMolecule(source);
          int k = i;
          for (int j = n; j > 1; j--) {
            if (k % j != j - 1) m.swapAtoms(k % j, j - 1);
            k /= j;
          }
          if (reverse == 1)
            for (int b = 0; b < m.getAllBonds() / 2; b++) m.swapBonds(b, m.getAllBonds() - 1 - b);
          m.ensureHelperArrays(Molecule.cHelperCIP);
          assertEquals(source.getIDCode(), m.getIDCode());
          ConformerSet set = sets.generateConformerSet(m);
          assertFalse(set.isEmpty());
          if (n == 5 && set.size() == 1) collapsed++;
          for (Conformer c : set) {
            rows++;
            if (!(error(c, n == 4 ? 6 : 8) <= 2e-7)) wrong++;
          }
        }
    }
    // Seed-specific counts are observations. The geometric condition is independent.
    assertEquals(PIN ? 1104 : 1584, rows);
    assertEquals(PIN ? 1016 : 0, wrong);
    assertEquals(PIN ? 48 : 0, collapsed);
  }

  @Test
  void largestFragment() {
    // The twelve discarded propane atoms put a butane terminal outside the
    // generated array, even after all ten butane hydrogens have been added.
    StereoMolecule mixture = molecule("CCC.CCC.CCC.CCC.CCCC");
    ConformerSetGenerator generator = new ConformerSetGenerator(8);
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> generator.generateConformerSet(mixture));
    else {
      ConformerSet selected = generator.generateConformerSet(mixture);
      assertFalse(selected.isEmpty());
      for (Conformer c : selected) {
        assertEquals(14, c.getMolecule().getAllAtoms());
        assertEquals(0, error(c, 6), 2e-7);
      }
    }
    ConformerSet set = new ConformerSetGenerator(CAP).generateConformerSet(molecule("N.CCCC"));
    assertFalse(set.isEmpty());
    for (Conformer c : set) {
      assertEquals(4, c.getMolecule().getAtoms());
      if (PIN) assertTrue(error(c, 6) > 0.1);
      else assertEquals(0, error(c, 6), 2e-7);
    }
  }

  @Test
  void stopAndCap() {
    ConformerSetGenerator sets = new ConformerSetGenerator(1);
    StereoMolecule m = molecule("CCCC");
    assertEquals(1, sets.generateConformerSet(m).size());
    ConformerSetGenerator stopped = new ConformerSetGenerator(false, SEED);
    stopped.setThreadMaster(() -> true);
    assertTrue(stopped.generateConformerSet(m).size() <= 1);
    assertEquals(0, new ConformerSetGenerator(0).generateConformerSet(m).size());
    assertEquals(4, m.getAllAtoms());
  }
}
