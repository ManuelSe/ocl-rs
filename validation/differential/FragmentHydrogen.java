import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.HydrogenAssembler;
import com.actelion.research.chem.shredder.Fragmenter3D;
import java.util.*;

public class FragmentHydrogen {
  record Site(String smiles, int z, int charge, int count, double angle) {
    boolean nitrile() {
      return smiles.equals("CC#N");
    }
  }

  static final Site[] sites = {
      new Site("C", 6, 0, 4, 109.47122),
      new Site("[NH4+]", 7, 1, 4, 109.47122),
      new Site("[BH4-]", 5, -1, 4, 109.47122),
      new Site("[SiH4]", 14, 0, 4, 109.47122),
      new Site("O", 8, 0, 2, 104.45),
      new Site("S", 16, 0, 2, 92.1),
      new Site("N", 7, 0, 3, 109.47),
      new Site("B", 5, 0, 3, 120),
      new Site("CC#N", 6, 0, 3, 109.938)
  };

  static double angle(Coordinates a, Coordinates b) {
    return Math.toDegrees(Math.acos(a.dot(b) / (a.getLength() * b.getLength())));
  }

  static String inspect(StereoMolecule m, Site s, boolean encoded) {
    int heavy = s.nitrile() ? 3 : 1;
    if (m.getAllAtoms() != heavy + s.count || m.getAllBonds() != heavy + s.count - 1)
      return "count";
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (m.getAtoms() != heavy) return "elements";
    int parent = m.getConnAtom(heavy, 0);
    if (m.getAtomicNo(parent) != s.z || m.getAtomCharge(parent) != s.charge)
      return "parent";
    var vectors = new ArrayList<Coordinates>();
    Coordinates p = m.getAtomCoordinates(parent);
    for (int i = heavy; i < m.getAllAtoms(); i++) {
      if (m.getAtomicNo(i) != 1 || m.getAtomCharge(i) != 0 || m.getAllConnAtoms(i) != 1
          || m.getConnAtom(i, 0) != parent || m.getConnBondOrder(i, 0) != 1)
        return "bond";
      Coordinates v = m.getAtomCoordinates(i).subC(p);
      double r = v.getLength();
      if (!(r > 0.5 && r < 2)) return "radius";
      for (Coordinates w : vectors) {
        if (!(Math.abs(r - w.getLength()) <= (encoded ? 0.003 : 1e-10))) return "length";
        if (!(Math.abs(angle(v, w) - s.angle) <= (encoded ? 0.20 : 0.10))) return "angle";
      }
      if (s.nitrile()) {
        Coordinates axis = m.getAtomCoordinates(m.getConnAtom(parent, 0)).subC(p);
        if (!(Math.abs(angle(v, axis) - 109) <= (encoded ? 0.20 : 0.10))) return "axis";
      }
      vectors.add(v);
    }
    return "pass";
  }

  static StereoMolecule make(Site s, Coordinates offset) {
    var m = new SmilesParser().parseMolecule(s.smiles);
    m.getAtomCoordinates(0).set(offset);
    if (s.nitrile()) {
      var v = offset.getLength() == 0 ? new Coordinates(1, 0, 0) : offset.unitC();
      m.getAtomCoordinates(1).set(offset.addC(v.scaleC(1.46)));
      m.getAtomCoordinates(2).set(offset.addC(v.scaleC(2.62)));
    }
    return m;
  }

  public static void main(String[] args) {
    List<Coordinates> offsets = new ArrayList<>();
    for (int i = -1; i <= 1; i++)
      for (int j = -1; j <= 1; j++)
        for (int k = -1; k <= 1; k++) offsets.add(new Coordinates(i, j, k));
    offsets.add(new Coordinates(.6, .7, .8));
    offsets.add(new Coordinates(-.6, -.7, -.8));
    offsets.add(new Coordinates(1.2, 1.4, 1.6));
    var fragmenter = new Fragmenter3D(1, 10, 10f, 0, 0);
    int failed = 0;
    for (Site s : sites) {
      Map<String,Integer> results = new TreeMap<>();
      for (var offset : offsets) {
        var m = make(s, offset);
        var fragments = fragmenter.buildFragments(m, s.smiles, true);
        if (fragments.size() != 1) throw new AssertionError("fragment count");
        var f = fragments.get(0);
        var decoded = new IDCodeParser(false).getCompactMolecule(f.getIDCode(), f.getIDCoordinates());
        String original = inspect(m, s, false), read = inspect(decoded, s, true);
        var control = make(s, offset);
        var empty = fragmenter.buildFragments(control, s.smiles, false);
        if (empty.size() != 1 || control.getAllAtoms() != (s.nitrile() ? 3 : 1))
          throw new AssertionError("hydrogen-free control");
        var copy = make(s, offset);
        copy.ensureHelperArrays(Molecule.cHelperRings);
        var assembler = new HydrogenAssembler(copy);
        try {
          assembler.getImplicitHydrogenPositions(-1);
          throw new AssertionError("invalid index accepted");
        } catch (IndexOutOfBoundsException expected) {
          // Reuse after failure is a robustness challenge outside the valid index domain.
        }
        int added = assembler.addImplicitHydrogens();
        String retry = added == s.count ? inspect(copy, s, false) : "report";
        results.merge(original + "/" + read + "/" + retry, 1, Integer::sum);
        if (!original.equals("pass") || !read.equals("pass") || !retry.equals("pass")) failed++;
      }
      System.out.println(s.smiles + " " + results);
    }
    if (failed != 0) throw new AssertionError(failed);
  }
}
