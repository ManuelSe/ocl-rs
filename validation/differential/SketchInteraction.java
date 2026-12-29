import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.util.Sketch;
import java.nio.*;
import java.security.MessageDigest;
import java.util.*;

/**
 * Synthetic mapped acid-base reactions, plus molecule and query-list controls. Java 21. Use a fresh
 * JVM for each reader/writer pair.
 */
public class SketchInteraction {
  static void require(boolean ok, String field) {
    if (!ok) throw new IllegalStateException(field);
  }

  static int atom(StereoMolecule m, int z, double x, double y) {
    int a = m.addAtom(z);
    m.setAtomX(a, x);
    m.setAtomY(a, y);
    m.setAtomMapNo(a, 301 + a, false);
    return a;
  }

  // Linear alanine oligomer. Replace the terminal residues with glycine
  // (-1 heavy atom) or serine (+1) to hit exact growth boundaries.
  static StereoMolecule peptide(int n, boolean protonated) {
    int residues = (n - 1) / 5;
    if ((n - 1) % 5 == 4) residues++;
    int delta = n - 1 - 5 * residues;
    var m = new StereoMolecule();
    int prev = -1;
    for (int r = 0; r < residues; r++) {
      int x = 3 * r;
      int amine = atom(m, 7, x, 1);
      if (prev != -1) m.addBond(prev, amine, cBondTypeSingle);
      if (r == 0 && protonated) m.setAtomCharge(amine, 1);
      int alpha = atom(m, 6, x + 1, 0);
      m.addBond(amine, alpha, cBondTypeSingle);
      if (r == 0) m.setAtomMass(alpha, 13);
      if (delta >= 0 || r < residues - 1) {
        int branch = atom(m, 6, x + 1, -1);
        m.addBond(alpha, branch, cBondTypeUp);
        if (delta > 0 && r >= residues - delta)
          m.addBond(branch, atom(m, 8, x + 1.7, -1.7), cBondTypeSingle);
      }
      prev = atom(m, 6, x + 2, 1);
      m.addBond(alpha, prev, cBondTypeSingle);
      m.addBond(prev, atom(m, 8, x + 2, 2), cBondTypeDouble);
    }
    atom(m, 8, 3 * residues, 0);
    m.addBond(prev, n - 1, cBondTypeSingle);
    m.ensureHelperArrays(cHelperCIP);
    require(m.getAllAtoms() == n && m.getAllBonds() == n - 1, "source-size");
    require(
        m.getAtomParity(1) == cAtomParity1 && m.getAtomESRType(1) == cESRTypeAbs,
        "source-parity-" + m.getAtomParity(1));
    return m;
  }

  static void same(StereoMolecule a, StereoMolecule b) {
    a.ensureHelperArrays(cHelperCIP);
    b.ensureHelperArrays(cHelperCIP);
    require(a.getAllAtoms() == b.getAllAtoms() && a.getAllBonds() == b.getAllBonds(), "size");
    require(a.isFragment() == b.isFragment(), "fragment");
    for (int i = 0; i < a.getAllAtoms(); i++) {
      require(
          Arrays.equals(a.getAtomList(i), b.getAtomList(i))
              && a.getAtomQueryFeatures(i) == b.getAtomQueryFeatures(i),
          "query-" + i);
      require(
          a.getAtomicNo(i) == b.getAtomicNo(i)
              && a.getAtomMass(i) == b.getAtomMass(i)
              && a.getAtomCharge(i) == b.getAtomCharge(i)
              && a.getAtomMapNo(i) == b.getAtomMapNo(i),
          "atom-" + i);
      require(
          a.getAtomParity(i) == b.getAtomParity(i) && a.getAtomESRType(i) == b.getAtomESRType(i),
          "stereo-" + i);
    }
    for (int j = 0; j < a.getAllBonds(); j++) {
      require(
          a.getBondAtom(0, j) == b.getBondAtom(0, j)
              && a.getBondAtom(1, j) == b.getBondAtom(1, j)
              && a.getBondOrder(j) == b.getBondOrder(j),
          "bond-" + j);
    }
    require(a.getIDCode().equals(b.getIDCode()), "identity");
  }

  static String digest(byte[] data) throws Exception {
    return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data));
  }

  static String current;

  static void molecule(int n, int query) throws Exception {
    var m = peptide(n, false);
    var received = new StereoMolecule();
    if (query != 0) {
      m.setAtomList(n - 1, new int[] {8, 16}, query < 0);
      m.ensureHelperArrays(cHelperCIP);
    }
    var bytes = Sketch.createSketchFromMol(m);
    current = digest(bytes);
    require(Sketch.createMolFromSketchBuffer(received, bytes), "read");
    same(m, received);
  }

  static StereoMolecule place(StereoMolecule m, double x, double y) {
    int n = m.getAllAtoms();
    double scale = 1000 / m.getAtomX(n - 1);
    for (int i = 0; i < n; i++) {
      m.setAtomX(i, x + m.getAtomX(i) * scale);
      m.setAtomY(i, y + m.getAtomY(i) * scale);
    }
    m.invalidateHelperArrays(cHelperParities);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static StereoMolecule water(double x, double y, boolean protonated) {
    var m = new StereoMolecule();
    atom(m, 8, x, y);
    m.setAtomMapNo(0, 1200, false);
    if (protonated) m.setAtomCharge(0, 1);
    return m;
  }

  record Box(int kind, int left, int top, int right, int bottom) {}

  static String boxes(byte[] data) {
    var buf = ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN);
    var rects = new ArrayList<Box>();
    int type = 0, participant = -1;
    double[] left = {Double.MAX_VALUE, Double.MAX_VALUE, Double.MAX_VALUE, Double.MAX_VALUE};
    double[] right = new double[4], top = left.clone();
    while (buf.hasRemaining()) {
      int tag = Byte.toUnsignedInt(buf.get());
      int end = buf.position() + Short.toUnsignedInt(buf.getShort());
      if (tag == 3) {
        type = Byte.toUnsignedInt(buf.get());
        if (type == 12) participant++;
      }
      if (tag == 22) {
        double x = buf.getFloat(), y = buf.getFloat();
        require(Double.isFinite(x) && Double.isFinite(y), "non-finite");
        left[participant] = Math.min(x, left[participant]);
        right[participant] = Math.max(x, right[participant]);
        top[participant] = Math.min(y, top[participant]);
      }
      if (tag == 13)
        rects.add(new Box(type, buf.getShort(), buf.getShort(), buf.getShort(), buf.getShort()));
      buf.position(end);
    }
    require(
        rects.stream().map(Box::kind).toList().equals(List.of(9, 19, 4, 9, 19)), "object-order");
    for (Box box : rects) {
      if (box.right <= box.left || box.bottom < box.top) return "wrap";
      if (box.kind == 19)
        require(box.right - box.left == 300 && box.bottom - box.top == 40, "chiral-marker");
      if (box.kind == 9) require(box.right - box.left == 20 && box.bottom - box.top == 20, "plus");
    }
    for (int i = 0; i < 3; i++) {
      var sign = rects.get(i == 0 ? 0 : i + 1);
      if (!(right[i] < sign.left && sign.right < left[i + 1])) return "misplaced";
    }
    for (int i : new int[] {1, 3}) {
      var marker = rects.get(i == 1 ? 1 : 4);
      if (Math.abs(marker.left - right[i] - 10) > 1 || Math.abs(marker.top - top[i] + 50) > 1)
        return "marker";
    }
    return "ok";
  }

  static String bounds;

  static void reaction(int n, int x, int y, int offset) throws Exception {
    var rxn = new Reaction();
    rxn.addReactant(water(x, y, true));
    rxn.addReactant(place(peptide(n, false), x + 500, y));
    rxn.addProduct(water(x + 2500, y + offset, false));
    rxn.addProduct(place(peptide(n, true), x + 3000, y + offset));
    var before = coordinates(rxn);
    byte[] bytes = Sketch.createSketchFromReaction(rxn);
    current = digest(bytes);
    bounds = boxes(bytes);
    require(Arrays.equals(before, coordinates(rxn)), "mutation");
    var read = new Reaction();
    require(Sketch.createReactionFromSketchBuffer(read, bytes), "read");
    require(read.getReactants() == 2 && read.getProducts() == 2, "sides-" + read.getReactants());
    for (int i = 0; i < 4; i++) same(rxn.getMolecule(i), read.getMolecule(i));
    // A single positive scale must preserve the drawing and all orientations.
    var after = coordinates(read);
    require(after.length == before.length, "positions");
    double scale = (after[after.length - 2] - after[0]) / 4000;
    require(scale > 0 && Double.isFinite(scale), "scale");
    for (int i = 0; i < after.length; i++) {
      double delta = (before[i] - before[i % 2]) * scale;
      double err = Math.abs(after[i] - after[i % 2] - delta);
      // The inputs are stored as 32-bit floats. Bound the error of each difference
      // by the ulps of its endpoints and the scale-defining endpoints.
      double limit =
          Math.ulp((float) after[i])
              + Math.ulp((float) after[i % 2])
              + Math.abs((before[i] - before[i % 2]) / 4000)
                  * (Math.ulp((float) after[0]) + Math.ulp((float) after[after.length - 2]));
      require(err <= limit, "geometry");
    }
  }

  static double[] coordinates(Reaction reaction) {
    var out = new java.util.ArrayList<Double>();
    for (int k = 0; k < reaction.getMolecules(); k++) {
      var m = reaction.getMolecule(k);
      for (int a = 0; a < m.getAllAtoms(); a++) {
        out.add(m.getAtomX(a));
        out.add(m.getAtomY(a));
      }
    }
    return out.stream().mapToDouble(Double::doubleValue).toArray();
  }

  static void probe(int n, int query, int[] position) throws Exception {
    current = "-";
    bounds = "-";
    var status = "ok";
    try {
      if (position == null) molecule(n, query);
      else reaction(n, position[0], position[1], position[2]);
    } catch (ArrayIndexOutOfBoundsException e) {
      status = "index";
    } catch (IllegalStateException e) {
      status = e.getMessage();
    }
    String label =
        position == null
            ? (query == 0 ? "mol" : query < 0 ? "exclude" : "include")
            : "rx-" + position[0] + "-" + position[1] + "-" + position[2];
    System.out.println(n + " " + label + " " + status + " " + bounds + " " + current);
  }

  static void reject(String reason, java.util.function.Consumer<StereoMolecule> mutation) {
    var a = peptide(11, false);
    var b = peptide(11, false);
    mutation.accept(b);
    try {
      same(a, b);
    } catch (IllegalStateException ex) {
      if (ex.getMessage().startsWith(reason)) return;
      throw ex;
    }
    throw new AssertionError(reason);
  }

  public static void main(String[] args) throws Exception {
    reject("atom", m -> m.setAtomCharge(0, 1));
    reject("atom", m -> m.setAtomMapNo(1, 123, false));
    reject("atom", m -> m.setAtomMass(1, 0));
    reject("stereo", m -> m.setBondType(1, cBondTypeDown));
    reject("fragment", m -> m.setAtomList(10, new int[] {8, 16}, false));
    for (int n : new int[] {11, 255, 256, 257, 511, 512, 513}) {
      for (int query : new int[] {0, 1, -1}) probe(n, query, null);
      for (int[] position :
          new int[][] {
            {-6000, -4000, 0},
            {0, 1000, 0},
            {28457, 1000, 0},
            {28458, 1000, 0},
            {28767, 1000, 0},
            {28768, 1000, 0},
            {30000, 34000, 0},
            {51000, 51000, 0},
            {51000, 51000, 50000}
          }) probe(n, 0, position);
    }
  }
}
