import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.Molecule3D.*;
import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.*;
import java.util.*;

public class MaskedEditPaths {
  static StereoMolecule parse(String s, int seed, boolean explicit) {
    var p = new SmilesParser(explicit ? SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT : 0);
    p.setRandomSeed(seed);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static String[] cases = {
    "N[C@@]([H])(C)C(=O)O",
    "N[C@]([H])(C)C(=O)O",
    "N[C@@]([H])([C@@]([H])(O)C)C(=O)O",
    "N[C@]([H])([C@@]([H])(O)C)C(=O)O",
    "N[C@@]([H])([C@]([H])(O)C)C(=O)O",
    "N[C@]([H])([C@]([H])(O)C)C(=O)O",
    "N[C@@]([H])(Cc1ccccc1)C(=O)O",
    "N[C@]([H])(Cc1ccccc1)C(=O)O",
    "C[C@@]([H])(O)C(=O)O",
    "C[C@]([H])(O)C(=O)O"
  };

  static void require(boolean ok, String s) {
    if (!ok) throw new IllegalStateException(s);
  }

  static String copy(StereoMolecule m, String reference, int mode) {
    try {
      var keep = new StereoMolecule();
      if (mode < 4) {
        boolean atoms = mode % 2 == 0;
        boolean ring = mode >= 2;
        boolean[] selection = new boolean[atoms ? m.getAllAtoms() : m.getAllBonds()];
        Arrays.fill(selection, 0, atoms ? m.getAtoms() : m.getBonds(), true);
        if (atoms) m.copyMoleculeByAtoms(keep, selection, ring, null);
        else m.copyMoleculeByBonds(keep, selection, ring, null);
      } else {
        var bits = new BitArray128();
        for (int j = 0; j < m.getBonds(); j++) bits.setBit(j);
        keep = new BondVector2IdCode(m).getFragment(bits).getMol();
      }
      keep.setFragment(false);
      keep.ensureHelperArrays(cHelperCIP);
      return keep.getIDCode().equals(reference) ? "ok" : "different";
    } catch (ArrayIndexOutOfBoundsException e) {
      return "index";
    }
  }

  static void stereo() {
    for (int i = 0; i < cases.length; i++)
      for (int seed : new int[] {1, 2, 3, 4, 5, 6, 7, 42}) {
        var s = cases[i];
        var m = parse(s, seed, true);
        var ref = parse(s.replace("]([H])", "H]"), seed, false);
        String id = ref.getIDCode();
        require(id.equals(m.getIDCode()), "source-" + i + "-" + seed);
        System.out.print("stereo " + i + " " + seed);
        for (int mode = 0; mode < 5; mode++) System.out.print(" " + copy(m, id, mode));
        m.invalidateHelperArrays(cHelperParities);
        m.ensureHelperArrays(cHelperRings);
        System.out.println(" " + copy(m, id, 4));
      }
  }

  static Molecule3D ligand() {
    var m = new Molecule3D();
    for (int i = 0; i < 6; i++) {
      m.addAtom(i == 0 ? 7 : i == 5 ? 8 : 6);
      m.setCoordinates(
          i, new Coordinates(i - 2.5, (i % 2 == 0 ? .5 : -.5), (i % 2 == 0 ? .25 : -.25)));
      m.setAtomMapNo(i, 401 + i, false);
      m.setAtomName(i, "site" + i);
      m.setPPP(i, new int[] {20 + i, 30 + i});
      m.setPartialCharge(i, i / 16.0);
      m.setAtomFlag(i, LIGAND, true);
      if (i > 0) m.addBond(i - 1, i, cBondTypeSingle);
    }
    m.setAtomCharge(0, 1);
    m.setAtomMass(0, 15);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static void inspect(Molecule3D src, Molecule3D target, int base, double dx) {
    require(target.getAllAtoms() == base + 6 && target.getAllBonds() == 5, "size");
    target.ensureHelperArrays(cHelperNeighbours);
    for (int j = base; j < base + 6; j++) {
      int i = j - base;
      require(
          target.getAtomX(j) == i - 2.5 + dx
              && target.getAtomY(j) == (i % 2 == 0 ? .5 : -.5)
              && target.getAtomZ(j) == (i % 2 == 0 ? .25 : -.25),
          "position");
      require(
          target.getAtomicNo(j) == src.getAtomicNo(i)
              && target.getAtomCharge(j) == (i == 0 ? 1 : 0)
              && target.getAtomMass(j) == (i == 0 ? 15 : 0)
              && target.getAtomMapNo(j) == 401 + i,
          "identity");
      require(
          target.getPartialCharge(j) == i / 16.0
              && target.getAtomName(j).equals("site" + i)
              && target.isAtomFlag(j, LIGAND),
          "metadata");
      require(
          Arrays.equals(target.getPPP(j), new int[] {20 + i, 30 + i})
              && target.getPPP(j) != src.getPPP(i),
          "ownership");
      if (i > 0) require(target.getBondOrder(target.getBond(j - 1, j)) == 1, "bond");
    }
  }

  static Molecule3D receptor() {
    var m = new Molecule3D();
    int a = m.addAtom(8);
    m.setAtomX(a, 14);
    m.setAtomFlag(a, RIGID, true);
    return m;
  }

  static void insert(int dx) {
    var host = receptor();
    var lig = ligand();
    String old = lig.getIDCode();
    insertLigand(host, lig, dx == 0 ? null : new Coordinates(dx, 0, 0));
    require(
        host.getAtomX(0) == 14 && host.isAtomFlag(0, RIGID) && !host.isAtomFlag(0, LIGAND), "host");
    require(lig.getAtomX(0) == -2.5 && lig.getIDCode().equals(old), "source");
    inspect(lig, host, 1, dx > 5 ? dx : 0);
  }

  static void extract() {
    var lig = ligand();
    int a = lig.addAtom(8);
    lig.setAtomFlag(a, RIGID, true);
    lig.setAtomX(a, 14);
    lig.ensureHelperArrays(cHelperNeighbours);
    var extracted = extractLigands(lig);
    require(extracted.size() == 1, "component-count");
    inspect(lig, extracted.getFirst(), 0, 0);
  }

  static void append(boolean warm, boolean rigid) {
    var m = new Molecule3D();
    m.setAtomFlag(m.addAtom(6), LIGAND, true);
    if (rigid) m.setAtomFlag(m.addAtom(8), RIGID, true);
    if (warm) require(m.getNMovables() == 1, "initial");
    int a = m.addAtom(8);
    m.setAtomMapNo(a, 55, false);
    m.addBond(0, a, cBondTypeSingle);
    m.ensureHelperArrays(cHelperNeighbours);
    var query = new Molecule3D();
    query.addAtom(8);
    query.ensureHelperArrays(cHelperNeighbours);
    var matches = getFragmentMatches(query, m);
    require(matches.size() == 1 && m.getAtomMapNo(matches.getFirst()[0]) == 55, "missing-oxygen");
  }

  static void delete() {
    var m = new Molecule3D();
    m.setAtomFlag(m.addAtom(6), LIGAND, true);
    m.setAtomFlag(m.addAtom(8), LIGAND, true);
    m.addBond(0, 1, cBondTypeSingle);
    require(m.getNMovables() == 2, "initial");
    m.deleteAtom(1);
    m.ensureHelperArrays(cHelperNeighbours);
    var query = new Molecule3D();
    query.addAtom(6);
    query.ensureHelperArrays(cHelperNeighbours);
    var matches = getFragmentMatches(query, m);
    require(matches.size() == 1 && matches.getFirst()[0] == 0, "deleted-hit");
  }

  static void metal() {
    var m = parse("N->[Cu+2]<-N", 42, false);
    for (int subset : new int[] {1, 2, 3}) {
      var bits = new BitArray128();
      for (int b = 0; b < 2; b++) if ((subset & (1 << b)) != 0) bits.setBit(b);
      var part = new BondVector2IdCode(m).getFragment(bits).getMol();
      int size = Integer.bitCount(subset);
      require(part.getAllBonds() == size && part.getAllAtoms() == size + 1, "endpoints");
      for (int b = 0; b < size; b++) {
        int x = part.getBondAtom(0, b), y = part.getBondAtom(1, b);
        if (part.getAtomicNo(x) == 7) {
          int t = x;
          x = y;
          y = t;
        }
        require(
            part.getAtomicNo(x) == 29
                && part.getAtomCharge(x) == 2
                && part.getAtomicNo(y) == 7
                && part.getBondType(b) == cBondTypeMetalLigand,
            "coordination");
      }
    }
  }

  static void check(String name, Runnable run) {
    String status = "ok";
    try {
      run.run();
    } catch (StackOverflowError e) {
      status = "stack";
    } catch (IllegalStateException e) {
      status = e.getMessage();
    } catch (RuntimeException e) {
      status = e.getClass().getSimpleName();
    }
    System.out.println(name + " " + status);
  }

  public static void main(String[] args) {
    check("coordination", MaskedEditPaths::metal);
    check("extract", MaskedEditPaths::extract);
    for (int d : new int[] {0, 5, 8}) check("insert-" + d, () -> insert(d));
    for (boolean warm : new boolean[] {false, true})
      for (boolean rigid : new boolean[] {false, true})
        check("append-" + warm + "-" + rigid, () -> append(warm, rigid));
    check("delete", MaskedEditPaths::delete);
    stereo();
  }
}
