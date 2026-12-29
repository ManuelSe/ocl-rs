import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import java.util.*;

public class ReviewPhysical {
  static final int[][] xyz = {{0, 0, 0}, {1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  // Negative labels distinguish hydrogen isotopes.
  static final int[][] labels = {{6, 17, 9, -2, 1}, {6, 9, -3, -2, 1}, {6, 53, 35, 17, 9}};
  static final double[][] lengths = {
    {0, 1.78, 1.36, 1.09, 1.10}, {0, 1.36, 1.08, 1.09, 1.10}, {0, 2.14, 1.94, 1.78, 1.36}
  };

  static int element(int id) {
    return id < 0 ? 1 : id;
  }

  static int tag(StereoMolecule m, int i) {
    return m.getAtomicNo(i) == 1 && m.getAtomMass(i) > 0 ? -m.getAtomMass(i) : m.getAtomicNo(i);
  }

  static void require(boolean ok, String msg) {
    if (!ok) throw new AssertionError(msg);
  }

  static StereoMolecule make(int k, int[] order, int mirror, boolean second) {
    var m = new StereoMolecule();
    int carbon = -1;
    for (int i : order) {
      int label = labels[k][i];
      int a = m.addAtom(element(label));
      if (i == 0) carbon = a;
      if (label < 0) m.setAtomMass(a, -label);
      double scale = lengths[k][i] / Math.sqrt(3);
      double x = mirror * scale * xyz[i][0], y = scale * xyz[i][1], z = scale * xyz[i][2];
      if (second) m.getAtomCoordinates(a).set(.31 - y, x - .43, z + .28);
      else m.getAtomCoordinates(a).set(x, y, z);
    }
    for (int i = 0; i < 5; i++) if (i != carbon) m.addBond(carbon, i, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static double distance(Coordinates a, Coordinates b) {
    return Math.hypot(Math.hypot(a.x - b.x, a.y - b.y), a.z - b.z);
  }

  static double determinant(Coordinates a, Coordinates b, Coordinates c) {
    return a.x * (b.y * c.z - b.z * c.y)
        - a.y * (b.x * c.z - b.z * c.x)
        + a.z * (b.x * c.y - b.y * c.x);
  }

  static void check(StereoMolecule m, int k, int mirror, boolean second, double tol) {
    require(m.getAllAtoms() == 5 && m.getAllBonds() == 4, "size");
    Coordinates[] pos = new Coordinates[5];
    int center = -1;
    for (int i = 0; i < 5; i++) {
      int label = tag(m, i);
      for (int j = 0; j < 5; j++)
        if (labels[k][j] == label) {
          if (j == 0) center = i;
          pos[j] = m.getAtomCoordinates(i);
        }
    }
    for (var p : pos) require(p != null, "isotope");
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    require(m.getAllConnAtoms(center) == 4, "connectivity");
    Coordinates[] vectors = new Coordinates[5];
    for (int i = 1; i < 5; i++)
      vectors[i] = new Coordinates(pos[i].x - pos[0].x, pos[i].y - pos[0].y, pos[i].z - pos[0].z);
    require(mirror * determinant(vectors[1], vectors[2], vectors[3]) > 0, "orientation");
    for (int i = 1; i < 5; i++) {
      double r = lengths[k][i];
      require(Math.abs(distance(pos[i], pos[0]) - r) < tol, "radius");
      for (int j = 1; j < i; j++) {
        double s = lengths[k][j];
        require(
            Math.abs(distance(pos[i], pos[j]) - Math.sqrt(r * r + s * s + 2 * r * s / 3)) < tol,
            "pair");
      }
    }
    require(
        distance(pos[0], second ? new Coordinates(.31, -.43, .28) : new Coordinates()) < tol,
        "pose");
    for (int i = 1; i < 5; i++) {
      double s = lengths[k][i] / Math.sqrt(3);
      int[] v = xyz[i];
      var expected =
          second
              ? new Coordinates(-s * v[1], mirror * s * v[0], s * v[2])
              : new Coordinates(mirror * s * v[0], s * v[1], s * v[2]);
      require(distance(vectors[i], expected) < tol, "vector");
    }
  }

  static void trial(int k, int[] order, int mirror, int path) {
    var m = make(k, order, mirror, false);
    var next = make(k, order, mirror, true);
    check(m, k, mirror, false, 1e-10);
    check(next, k, mirror, true, 1e-10);
    var first = new MolecularVolume(m);
    var second = new MolecularVolume(next);
    if (path == 3) {
      var h = new DescriptorHandlerShape(true);
      var poses = new ConformerSet();
      poses.add(new Conformer(next));
      var descriptor = h.createDescriptor(poses);
      require(!h.calculationFailed(descriptor), "create");
      var copy = h.decode(h.encode(descriptor));
      require(!h.calculationFailed(copy), "restore");
      var restored = copy.getConformer(0);
      h.getPreProcessTransformations().get(0).apply(restored);
      check(restored, k, mirror, true, .003);
      return;
    }
    if (path != 0) {
      if (path == 1) first.update(next);
      else first.update(new Conformer(next));
      check(new PheSAMolecule(m, first).getConformer(first), k, mirror, true, 1e-10);
      return;
    }
    var shape = new PheSAMolecule(m, new ArrayList<>(List.of(first, second)));
    var h = new DescriptorHandlerShape(true);
    String orig = first.encodeFull() + second.encodeFull();
    String text = h.encode(shape);
    require(orig.equals(first.encodeFull() + second.encodeFull()), "mutation");
    require(text.equals(h.encode(shape)), "repeat");
    var copy = h.decode(text);
    require(!h.calculationFailed(copy) && copy.getVolumes().size() == 2, "decode");
    for (int i = 0; i < 2; i++) {
      var v = copy.getVolumes().get(i);
      for (var g : v.getAtomicGaussians())
        require(g.getAtomicNo() == copy.getMolecule().getAtomicNo(g.getAtomId()), "element");
      check(copy.getConformer(i), k, mirror, i == 1, .003);
      check(copy.getConformerAsConformer(i).toMolecule(null), k, mirror, i == 1, .003);
    }
  }

  static boolean inverse;
  static int failures;
  static final Map<String, Integer> counts = new TreeMap<>();

  static void permutations(int[] order, int at) {
    if (at == 5) {
      for (int k = 0; k < 3; k++)
        for (int mirror : new int[] {1, -1})
          for (int path = inverse ? 3 : 0; path < (inverse ? 4 : 3); path++) {
            String status = "pass";
            try {
              trial(k, order, mirror, path);
            } catch (RuntimeException | AssertionError ex) {
              status =
                  ex instanceof AssertionError ? ex.getMessage() : ex.getClass().getSimpleName();
              failures++;
            }
            counts.merge(k + " " + path + " " + status, 1, Integer::sum);
          }
      return;
    }
    for (int i = at; i < 5; i++) {
      int temp = order[at];
      order[at] = order[i];
      order[i] = temp;
      permutations(order, at + 1);
      order[i] = order[at];
      order[at] = temp;
    }
  }

  public static void main(String[] args) {
    require(
        args.length == 1 && (args[0].equals("core") || args[0].equals("inverse")),
        "choose core or inverse");
    inverse = args[0].equals("inverse");
    // Reflection leaves every distance unchanged. It must still fail handedness.
    for (int k = 0; k < 3; k++) {
      var reflected = make(k, new int[] {0, 1, 2, 3, 4}, -1, false);
      try {
        check(reflected, k, 1, false, 1e-10);
        throw new AssertionError("accepted reflection");
      } catch (AssertionError ex) {
        require(ex.getMessage().equals("orientation"), "reflection");
      }
    }
    permutations(new int[] {0, 1, 2, 3, 4}, 0);
    counts.forEach((key, n) -> System.out.println(key + " " + n));
    require(failures == 0, "failures=" + failures);
  }
}
