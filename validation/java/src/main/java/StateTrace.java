import static java.nio.charset.StandardCharsets.UTF_8;

import com.actelion.research.chem.*;
import com.google.gson.*;
import java.io.*;
import java.util.*;

/** Offline executor for schema-validated, versioned development cases only. */
public final class StateTrace {
  record Atom(int z, int charge, int isotope, int radical, int map, String label) {}

  record Edge(int a, int b, int order) {}

  record Table(List<Atom> atoms, List<Edge> bonds) {}

  record Prepared(Integer parity, Integer cip, int ringSize, boolean aromatic) {}

  record Frame(
      int statusBefore,
      Table raw,
      int[] atomMap,
      int[] bondMap,
      int statusAfter,
      Table ready,
      int atoms,
      int bonds,
      List<Prepared> atomInfo,
      List<Prepared> bondInfo,
      String idcode) {}

  record Edit(String op, int index, int value) {}

  record Case(String id, String smiles, List<Edit> edits) {}

  record Observation(String id, List<Frame> frames) {}

  static Table table(StereoMolecule m) {
    var atoms = new ArrayList<Atom>();
    var bonds = new ArrayList<Edge>();
    for (int i = 0; i < m.getAllAtoms(); i++)
      atoms.add(
          new Atom(
              m.getAtomicNo(i),
              m.getAtomCharge(i),
              m.getAtomMass(i),
              m.getAtomRadical(i),
              m.getAtomMapNo(i),
              m.getAtomCustomLabel(i)));
    for (int i = 0; i < m.getAllBonds(); i++)
      bonds.add(new Edge(m.getBondAtom(0, i), m.getBondAtom(1, i), m.getBondOrder(i)));
    return new Table(atoms, bonds);
  }

  static Frame capture(StereoMolecule m, boolean coordinates) {
    int before = m.getHelperArrayStatus();
    Table raw = table(m);
    int[] atomMap = m.getHandleHydrogenMap(), bondMap = m.getHandleHydrogenBondMap();
    m.ensureHelperArrays(coordinates ? Molecule.cHelperCIP : Molecule.cHelperRings);
    int after = m.getHelperArrayStatus();
    var atoms = new ArrayList<Prepared>();
    var bonds = new ArrayList<Prepared>();
    for (int i = 0; i < m.getAtoms(); i++)
      atoms.add(
          new Prepared(
              coordinates ? m.getAtomParity(i) : null,
              coordinates ? m.getAtomCIPParity(i) : null,
              m.getAtomRingSize(i),
              m.isAromaticAtom(i)));
    for (int i = 0; i < m.getBonds(); i++)
      bonds.add(
          new Prepared(
              coordinates ? m.getBondParity(i) : null,
              coordinates ? m.getBondCIPParity(i) : null,
              m.getBondRingSize(i),
              m.isAromaticBond(i)));
    return new Frame(
        before,
        raw,
        atomMap,
        bondMap,
        after,
        table(m),
        m.getAtoms(),
        m.getBonds(),
        atoms,
        bonds,
        m.getIDCode());
  }

  static int index(int i, int n) {
    return Objects.checkIndex(i, n);
  }

  static void edit(StereoMolecule m, Edit op) {
    int i = op.index();
    switch (op.op()) {
      case "addAtom" -> m.addAtom(i);
      case "addBond" ->
          m.addBond(
              index(i, m.getAllAtoms()),
              index(op.value(), m.getAllAtoms()),
              Molecule.cBondTypeSingle);
      case "charge" -> m.setAtomCharge(index(i, m.getAllAtoms()), op.value());
      case "isotope" -> m.setAtomMass(index(i, m.getAllAtoms()), op.value());
      case "order" ->
          m.setBondType(
              index(i, m.getAllBonds()),
              new int[] {
                    0, Molecule.cBondTypeSingle, Molecule.cBondTypeDouble, Molecule.cBondTypeTriple
                  }
                  [op.value()]);
      case "deleteAtom" -> m.deleteAtom(index(i, m.getAllAtoms()));
      case "deleteBond" -> m.deleteBond(index(i, m.getAllBonds()));
      case "map" -> m.setAtomMapNo(index(i, m.getAllAtoms()), op.value(), false);
      default -> throw new IllegalArgumentException("unknown edit");
    }
  }

  static Observation observe(Case c) {
    boolean parsed = c.smiles() != null;
    var m = parsed ? Runner.parse(c.smiles()) : new StereoMolecule();
    if (m == null) throw new IllegalArgumentException("unexpected null " + c.id());
    var frames = new ArrayList<Frame>();
    frames.add(capture(m, parsed));
    for (Edit op : c.edits()) {
      edit(m, op);
      frames.add(capture(m, false));
    }
    return new Observation(c.id(), frames);
  }

  public static void main(String[] args) throws IOException {
    var out = new PrintWriter(System.out, true, UTF_8);
    var in = new BufferedReader(new InputStreamReader(System.in, UTF_8));
    System.setOut(new PrintStream(OutputStream.nullOutputStream()));
    for (String line; (line = in.readLine()) != null; ) {
      out.println(Runner.JSON.toJson(observe(Runner.JSON.fromJson(line, Case.class))));
    }
  }
}
