import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.DockingEngine.DockingResult;
import com.actelion.research.chem.docking.DockingEngine.ScoringFunction;
import com.actelion.research.chem.docking.DockingFailedException;
import java.util.List;
import org.junit.jupiter.api.Test;

class DockingReferenceTest {
  private static final boolean PIN = true;

  private static StereoMolecule shell() {
    StereoMolecule r = new StereoMolecule();
    int atom = r.addAtom(6);
    r.getAtomCoordinates(atom).set(5, 0, 0);
    for (int a : new int[] {-1, 1}) for (int b : new int[] {-1, 1}) {
      int h = r.addAtom(1);
      r.getAtomCoordinates(h).set(5+.625*a,.625*b,.625*a*b);
      r.addBond(atom,h,1);
    }
    r.ensureHelperArrays(Molecule.cHelperCIP);
    return r;
  }
  private static StereoMolecule reference() {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.getAtomCoordinates(0).set(-1.28, -1.45, 0);
    m.getAtomCoordinates(1).set(-.77, 0, 0);
    m.getAtomCoordinates(2).set(.77, 0, 0);
    m.getAtomCoordinates(3).set(1.28, -.725, 1.25);

    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }


  private static StereoMolecule parse(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static DockingEngine engine(StereoMolecule site) throws Exception {
    var e = new DockingEngine(shell(),site,0,1,12,ScoringFunction.CHEMPLP);
    e.setThreadMaster(() -> true);
    return e;
  }

  private static double[] xyz(StereoMolecule m) {
    double[] result = new double[3*m.getAllAtoms()];
    for (int i=0; i<m.getAllAtoms(); i++) {
      result[3*i] = m.getAtomX(i);
      result[3*i+1] = m.getAtomY(i);
      result[3*i+2] = m.getAtomZ(i);
    }
    return result;
  }

  private static DockingResult run(DockingEngine e, String smiles, boolean many) throws Exception {
    var c = parse(smiles);
    var result = many ? e.dockMolecule(c, 1)[0] : e.dockMolecule(c);
    assertSame(c,result.getInput());
    assertTrue(Double.isFinite(result.getScore()));
    assertEquals(c.getIDCode(),result.getPose().getIDCode());
    return result;
  }

  @Test void suppliedReference() throws Exception {
    var site = reference();
    var initial = xyz(site);
    var e = engine(site);
    var ref = reference();
    ref.translate(-2,0,0);
    var before = xyz(ref);
    e.setMCSReference(ref);
    var left = run(e,"CCCC",false);
    assertArrayEquals(before,xyz(ref));
    e.setMCSReference(site);
    var center = run(e,"CCCC",true);
    assertArrayEquals(initial,xyz(site));
    if (PIN) {
      assertArrayEquals(xyz(center.getPose()),xyz(left.getPose()));
      assertEquals(center.getScore(),left.getScore());
    } else {
      double shift = 0;
      for (int i=0; i<4; i++) shift += left.getPose().getAtomX(i)-center.getPose().getAtomX(i);
      assertTrue(shift/4 < -0.5, "Heavy centroid should move towards the displaced reference");
    }
  }

  @Test void sameReference() throws Exception {
    var site = reference();
    var e = engine(site);
    e.setMCSReference(site);
    var a = run(e,"CCCC",false);
    e.setMCSReference(null);
    e.setMCSReference(reference());
    var b = run(e,"CCCC",true);
    assertArrayEquals(xyz(a.getPose()),xyz(b.getPose()));
    assertEquals(a.getScore(),b.getScore());
  }

  // These atom and bond lists are consumed before Monte Carlo sampling.
  private static Object constraints(DockingEngine e, String kind) throws Exception {
    var f = DockingEngine.class.getDeclaredField("mcsConstrained"+kind);
    f.setAccessible(true);
    return f.get(e);
  }

  @Test void candidateBonds() throws Exception {
    var site = reference();
    var e = engine(site);
    e.setMCSReference(site);
    run(e,"CC",true);
    assertEquals(List.of(0,1),constraints(e,"Atoms"));
    assertEquals(PIN ? List.of(2) : List.of(0),constraints(e,"Bonds"));
    for (String smiles : List.of("CCCO","OCCC")) {
      var pose = run(e,smiles,false).getPose();
      pose.ensureHelperArrays(Molecule.cHelperNeighbours);
      var atoms = PIN && smiles.equals("CCCO") ? List.of(0,1,2) : List.of(1,2,3);
      assertEquals(atoms,constraints(e,"Atoms"));
      assertEquals(List.of(1,2),constraints(e,"Bonds"));
      assertEquals(PIN && smiles.equals("CCCO") ? 8 : 6,pose.getAtomicNo(atoms.get(0)));
      if (!PIN) {
        for (int i=0; i<2; i++)
          assertEquals(1+i,pose.getBond(atoms.get(i),atoms.get(i+1)));
      }
    }
  }

  @Test void fullCore() throws Exception {
    var site = reference();
    var e = engine(site);
    e.setMCSReference(site);
    run(e,"OCCCC",true);
    assertEquals(List.of(1,2,3,4),constraints(e,"Atoms"));
    assertEquals(List.of(1,2,3),constraints(e,"Bonds"));
  }

  @Test void disjointBonds() throws Exception {
    var site = reference();
    var e = engine(site);
    e.setMCSReference(site);
    for (boolean many : new boolean[]{false,true}) {
      var error = assertThrows(Exception.class, () -> run(e,"COCO",many));
      assertEquals(PIN ? IndexOutOfBoundsException.class : DockingFailedException.class,error.getClass());
    }
    run(e,"CCCC",true);
  }
}
