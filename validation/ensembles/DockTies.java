import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.DockingEngine.ScoringFunction;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.nio.ByteBuffer;

public class DockTies {
  private static StereoMolecule shell() {
    var r = new StereoMolecule();
    for (int x = -5; x <= 5; x += 5)
      for (int y = -5; y <= 5; y += 5)
        for (int z = -5; z <= 5; z += 5) {
          if (x == 0 && y == 0 && z == 0) continue;
          int c = r.addAtom(6);
          r.getAtomCoordinates(c).set(x, y, z);
          for (int a : new int[]{-1, 1})
            for (int b : new int[]{-1, 1}) {
              int h = r.addAtom(1);
              r.getAtomCoordinates(h).set(x + .625 * a, y + .625 * b, z + .625 * a * b);
              r.addBond(c, h, 1);
            }
        }
    r.ensureHelperArrays(Molecule.cHelperCIP);
    r.translate(11, -8, 3);
    return r;
  }

  private static StereoMolecule reference() {
    var m = new SmilesParser().parseMolecule("CCC");
    m.getAtomCoordinates(0).set(-1.28, -1.45, 0);
    m.getAtomCoordinates(1).set(-.77, 0, 0);
    m.getAtomCoordinates(2).set(.77, 0, 0);
    m.translate(11, -8, 3);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }


  private static double[] xyz(StereoMolecule m) {
    double[] result = new double[3 * m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      result[3*i] = m.getAtomX(i);
      result[3*i+1] = m.getAtomY(i);
      result[3*i+2] = m.getAtomZ(i);
    }
    return result;
  }

  private static String signature(StereoMolecule m) throws Exception {
    double[] x = xyz(m);
    var data = ByteBuffer.allocate(8 * x.length);
    for (double v : x) data.putDouble(v);
    return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data.array()));
  }

  private static void run(int mask, int starts) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(19);
    var q = parser.parseMolecule("CCCCC");
    var r = shell();
    var ref = reference();
    String inputs = signature(q) + signature(r) + signature(ref);
    for (int j = 0; j < (mask & 31); j++) System.identityHashCode(new Object());
    System.setProperty("tie.mask", Integer.toString(mask));
    System.out.print(mask + " " + inputs);
    var engine = new DockingEngine(r, ref, 3, starts, 12, ScoringFunction.CHEMPLP);
    engine.setMCSReference(ref);
    var results = engine.dockMolecule(q, 3 * starts);
    if (results.length != 3 * starts || !inputs.equals(signature(q) + signature(r) + signature(ref)))
      throw new AssertionError("pose count or input mutation");
    double prev = Double.NEGATIVE_INFINITY;
    for (var res : results) {
      if (!Double.isFinite(res.getScore()) || res.getScore() < prev || res.getInput() != q)
        throw new AssertionError("score or identity");
      prev = res.getScore();
      System.out.print(" p" + prev + "/" + signature(res.getPose()));
    }
    System.out.println();
  }

  public static void main(String[] args) throws Exception {
    if (args[0].equals("subsets")) {
      run(511, 3);
      for (int i = 1; i < 512; i++)
        if (Integer.bitCount(i) == 3) run(i, 1);
    } else {
      for (int i = 0; i < 20; i++) run(i, 1);
    }
  }
}
