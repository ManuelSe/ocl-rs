import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.ThreadMaster;
import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;
import org.openmolecules.chem.conf.so.*;

class GenerationLimitTest {
  private static final boolean PIN = true;

  static ConformationSelfOrganizer chain(int atoms) {
    var mol = new SmilesParser().parseMolecule("C".repeat(atoms));
    var so = new ConformationSelfOrganizer(mol, false);
    assertEquals(atoms, so.getMolecule().getAllAtoms());
    assertEquals(atoms-1, so.getMolecule().getBonds());
    return so;
  }

  static int firstThree(int atoms, int limit) {
    var so = chain(atoms);
    so.initializeConformers(123L, limit);
    for (int i=0; i<3; i++) {
      var next = so.getNextConformer();
      if (next == null) {
        assertNull(so.getNextConformer());
        return i;
      }
      assertEquals(atoms, next.getSize());
      assertTrue(Double.isFinite(next.getTotalStrain()));
    }
    return 3;
  }

  @Test
  void inferredMaximum() {
    // 31 internal single bonds. The nominal pool limit is 2^32.
    assertEquals(PIN ? 1 : 3, firstThree(34, -1));
  }

  @Test
  void explicitLimits() {
    assertEquals(1, firstThree(34, 1));
    assertEquals(3, firstThree(34, 8));
    var so = chain(34);
    so.setStopTime(1);
    so.initializeConformers(123L,-1);
    assertNull(so.getNextConformer());
    so.setStopTime(0);
    so.setThreadMaster(() -> true);
    so.initializeConformers(123L,3);
    assertNull(so.getNextConformer());
  }

  @Test
  void distanceProfile() {
    // Return counts are observations of the distance model, not lower bounds.
    assertEquals(PIN ? 2 : 1, firstThree(34, 2));
    assertEquals(PIN ? 3 : 2, firstThree(34, 3));
  }

  static class Recorder extends RigidFragmentProvider {
    long stop;
    ThreadMaster controller;

    Recorder() {
      super(123L, null, false);
    }

    @Override
    public void setThreadMaster(ThreadMaster controller) {
      super.setThreadMaster(controller);
      this.controller = controller;
    }

    @Override
    public void setStopTime(long stop) {
      super.setStopTime(stop);
      this.stop = stop;
    }
  }

  @Test
  void limitsPropagate() {
    var recorder = new Recorder();
    var g = new ConformerGenerator(123L, recorder);
    ThreadMaster cancel = () -> true;
    g.setThreadMaster(cancel);
    assertSame(cancel,recorder.controller);
    g.setThreadMaster(null);
    assertNull(recorder.controller);
    g.setTimeOut(5000);
    long before = System.currentTimeMillis();
    g.applyTimeOut();
    assertTrue(recorder.stop >= before+5000);
    assertTrue(recorder.stop <= System.currentTimeMillis()+5000);
    g.setTimeOut(0);
    g.applyTimeOut();
    assertEquals(0, recorder.stop);
    assertEquals(.90 * 1.20f, ConformerGenerator.getToleratedVDWRadius(1));
    assertEquals(.90 * 1.77f, ConformerGenerator.getToleratedVDWRadius(6));
    assertEquals(.90 * 1.50f, ConformerGenerator.getToleratedVDWRadius(8));
    assertEquals(.90 * 1.77f, ConformerGenerator.getToleratedVDWRadius(999));
  }

  @Test
  void methaneRelaxation() {
    var provider = new RigidFragmentProvider(123L, null, false);
    provider.forceFieldInitialize();
    var m = new StereoMolecule();
    m.addAtom(6);
    for (int x : new int[]{-1,1})
      for (int y : new int[]{-1,1}) {
        int h = m.addAtom(1);
        m.getAtomCoordinates(h).set(.72*x,.72*y,.72*x*y);
        m.addBond(0,h,Molecule.cBondTypeSingle);
      }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var tighter = new StereoMolecule(m);
    var direct = new StereoMolecule(m);
    double start = new ForceFieldMMFF94(m,ForceFieldMMFF94.MMFF94SPLUS).getTotalEnergy();
    double end = provider.forceFieldMinimize(m);
    assertTrue(Double.isFinite(end) && end < start);
    double reference = new ForceFieldMMFF94(m,ForceFieldMMFF94.MMFF94SPLUS).getTotalEnergy();
    assertEquals(reference,end,1e-9);
    var defaults = new ForceFieldMMFF94(direct,ForceFieldMMFF94.MMFF94SPLUS);
    assertEquals(0, defaults.minimise(4000,1e-4,1e-6));
    assertEquals(end, defaults.getTotalEnergy(), 1e-12);
    for (int i=0; i<=4; i++)
      assertEquals(0, direct.getAtomCoordinates(i).distance(m.getAtomCoordinates(i)),1e-12);
    // Keep the six original residual checks at 1e-8. The default misses four.
    assertEquals(4, outsideTetrahedralTarget(m));
    var extra = new ForceFieldMMFF94(tighter,ForceFieldMMFF94.MMFF94SPLUS);
    assertEquals(0, extra.minimise(4000,1e-6,1e-6));
    assertTrue(extra.getTotalEnergy() < end);
    assertEquals(0, outsideTetrahedralTarget(tighter));
  }

  static int outsideTetrahedralTarget(StereoMolecule m) {
    int failed = 0;
    double sum = 0;
    for (int i=1; i<=4; i++) {
      var p = m.getAtomCoordinates(i).subC(m.getAtomCoordinates(0));
      assertTrue(p.getLength()>1.0 && p.getLength()<1.2);
      for (int j=1; j<i; j++) {
        var q = m.getAtomCoordinates(j).subC(m.getAtomCoordinates(0));
        double cosine = p.dot(q)/(p.getLength()*q.getLength());
        if (Math.abs(cosine+1.0/3) > 1e-8) failed++;
        sum += cosine;
      }
    }
    assertEquals(-2, sum, 1e-8);
    return failed;
  }
}
