import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.nio.file.*;
import java.util.*;

public class CcdShape {
  static final DescriptorHandlerShape h = new DescriptorHandlerShape(true);
  // Absolute diagnostic threshold in Å. The span-based codec bound is separate.
  static final double EPS = .005;

  static int z(StereoMolecule m, int i) {
    return m.getAtomicNo(i);
  }

  static Coordinates p(StereoMolecule m, int i) {
    return m.getAtomCoordinates(i);
  }

  static String id(StereoMolecule m) {
    return new Canonizer(new StereoMolecule(m), Canonizer.COORDS_ARE_3D).getIDCode();
  }

  static double signed(StereoMolecule m, int[] a) {
    var u = p(m, a[0]).subC(p(m, a[3]));
    var v = p(m, a[1]).subC(p(m, a[3]));
    var w = p(m, a[2]).subC(p(m, a[3]));
    return u.cross(v).dot(w);
  }

  static String check(StereoMolecule raw, String mode) throws Exception {
    var m = new StereoMolecule(raw);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    if (m.getImplicitHydrogens() != 0) return "incomplete";
    if (mode.equals("canonical") || mode.equals("Hswap")) {
      m = new Canonizer(m, Canonizer.COORDS_ARE_3D).getCanMolecule(true);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      if (mode.equals("Hswap") && m.getAllAtoms() - m.getAtoms() > 1) {
        m.swapAtoms(m.getAtoms(), m.getAllAtoms() - 1);
        m.ensureHelperArrays(Molecule.cHelperCIP);
      }
    }
    PheSAMolecule shape;
    if (mode.equals("conf")) {
      var cs = new ConformerSet();
      cs.add(new Conformer(m));
      shape = h.createDescriptor(cs);
    } else if (mode.equals("two")) {
      var v = new MolecularVolume(m);
      var alt = new StereoMolecule(m);
      alt.translate(.75, -1.25, .5);
      alt.ensureHelperArrays(Molecule.cHelperCIP);
      shape = new PheSAMolecule(m, new ArrayList<>(List.of(v, new MolecularVolume(alt))));
    } else shape = new PheSAMolecule(m, new MolecularVolume(m));
    if (h.calculationFailed(shape)) return "createFailed";
    String before = shape.getVolumes().getFirst().encodeFull();
    String wire = h.encode(shape);
    var back = h.decode(wire);
    if (h.calculationFailed(back)) return "decodeFailed";
    var problems = new TreeSet<String>();
    if (!wire.equals(h.encode(shape)) || !before.equals(shape.getVolumes().getFirst().encodeFull()))
      problems.add("mutated");
    // The serializer writes the graph in canonical order. Recover correspondence
    // by matching positions on the uncompressed canonical molecule.
    var expected =
        new Canonizer(new StereoMolecule(shape.getMolecule()), Canonizer.COORDS_ARE_3D)
            .getCanMolecule(true);
    expected.ensureHelperArrays(Molecule.cHelperCIP);
    var source = shape.getMolecule();
    int n = source.getAllAtoms();
    if (expected.getAllAtoms() != n || back.getMolecule().getAllAtoms() != n) return "atomCount";
    int[] map = new int[n];
    for (int i = 0; i < n; i++) {
      map[i] = -1;
      for (int j = 0; j < n; j++)
        if (p(source, i).distance(p(expected, j)) < 1e-9 && z(source, i) == z(expected, j)) {
          if (map[i] != -1) return "ambiguous";
          map[i] = j;
        }
      if (map[i] < 0) return "unmapped";
    }
    if (mode.equals("canonical"))
      for (int i = 0; i < n; i++)
        if (map[i] != i) throw new AssertionError("control was not in canonical order");
    int centers = 0, donors = 0, features = 0, hydrogens = 0;
    double residual = 0, maxRatio = 0;
    double hmax = 0, amax = 0, gmax = 0, ppmax = 0, dmax = 0;
    for (int k = 0; k < shape.getVolumes().size(); k++) {
      var original = shape.getConformer(k);
      original.ensureHelperArrays(Molecule.cHelperCIP);
      var target = back.getConformer(k);
      target.ensureHelperArrays(Molecule.cHelperCIP);
      var shift = k == 0 ? new Coordinates() : new Coordinates(.75, -1.25, .5);
      if (!id(original).equals(id(target))) problems.add("id");
      var old = shape.getVolumes().get(k);
      var v = back.getVolumes().get(k);
      if (v.getAtomicGaussians().size() != old.getAtomicGaussians().size()) problems.add("count");
      for (var a : v.getAtomicGaussians()) {
        int idx = a.getAtomId();
        if (z(target, idx) != a.getAtomicNo()) problems.add("atom");
        if (a.getCenter().distance(p(expected, idx).addC(shift)) > EPS) problems.add("atomPos");
      }
      // The first volume stores one triple per heavy atom. Subsequent
      // volumes pack all heavy atoms together. H is always one block.
      double[] lo = {Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY};
      double[] hi = {Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY};
      for (int i = 0; i < n; i++) {
        int group = z(target, i) == 1 ? 1 : 0;
        var r = p(expected, i).addC(shift);
        hi[group] = Math.max(hi[group], Math.max(r.x, Math.max(r.y, r.z)));
        lo[group] = Math.min(lo[group], Math.min(r.x, Math.min(r.y, r.z)));
      }
      for (int i = 0; i < n; i++) {
        double diff = p(target, i).distance(p(expected, i).addC(shift));
        var r = p(expected, i).addC(shift);
        int group = z(expected, i) == 1 ? 1 : 0;
        double span =
            k == 0 && group == 0
                ? Math.max(r.x, Math.max(r.y, r.z)) - Math.min(r.x, Math.min(r.y, r.z))
                : hi[group] - lo[group];
        double bin = span * 1.000002 / 8192 + 1e-10;
        double ratio = diff / (Math.sqrt(3) * bin);
        if (!(ratio <= 1)) problems.add("bounds");
        maxRatio = Math.max(maxRatio, ratio);
        if (z(expected, i) == 1) {
          hydrogens++;
          hmax = Math.max(hmax, diff);
          if (!(diff <= EPS)) problems.add("h");
          if (target.getConnAtom(i, 0) != expected.getConnAtom(i, 0)) problems.add("hBond");
        } else {
          amax = Math.max(amax, diff);
          if (!(diff <= EPS)) problems.add("heavy");
        }
        for (int j = i + 1; j < n; j++) {
          double delta =
              Math.abs(
                  p(target, i).distance(p(target, j)) - p(expected, i).distance(p(expected, j)));
          gmax = Math.max(gmax, delta);
          if (!(delta <= 2 * EPS)) problems.add("geom");
        }
        if (expected.getAllConnAtoms(i) == 4) {
          int[] idx = new int[4];
          for (int j = 0; j < 4; j++) idx[j] = expected.getConnAtom(i, j);
          double volume = signed(expected, idx);
          if (Math.abs(volume) > .05) {
            centers++;
            if (signed(target, idx) * volume <= 0) problems.add("hand");
          }
        }
      }
      if (old.getPPGaussians().size() != v.getPPGaussians().size()) problems.add("ppCount");
      for (int i = 0; i < old.getPPGaussians().size(); i++) {
        features++;
        var a = old.getPPGaussians().get(i).getPharmacophorePoint();
        var b = v.getPPGaussians().get(i).getPharmacophorePoint();
        if (a.getFunctionalityIndex() != b.getFunctionalityIndex()) problems.add("ppType");
        if (map[a.getCenterID()] != b.getCenterID()) problems.add("ppIndex");
        if (!Arrays.equals(
            Arrays.stream(a.getAtomIndices()).map(t -> map[t]).toArray(), b.getAtomIndices()))
          problems.add("ppMembers");
        if (b instanceof DonorPoint) {
          donors++;
          var ids = b.getAtomIndices();
          if (z(target, ids[1]) != 1 || target.getConnAtom(ids[1], 0) != ids[0])
            problems.add("donor");
        }
        double cd = a.getCenter().distance(b.getCenter());
        double dd = a.getDirectionality().distance(b.getDirectionality());
        ppmax = Math.max(ppmax, cd);
        dmax = Math.max(dmax, dd);
        if (!(cd <= EPS)) problems.add("ppPos");
        if (k == 0) {
          // Full records regenerate features from the separately quantized
          // IDCode positions. Also compare relative to the first atom.
          var shiftError = p(back.getMolecule(), 0).subC(p(expected, 0));
          double relativePos = b.getCenter().subC(shiftError).distance(a.getCenter());
          if (!(relativePos <= EPS)) problems.add("ppRel");
          residual = Math.max(residual, relativePos);
        }
        if (!a.getClass().equals(b.getClass())) problems.add("ppKind");
        if (!(dd <= EPS)) problems.add("ppDir");
      }
    }
    String digest =
        java.util.HexFormat.of()
            .formatHex(
                java.security.MessageDigest.getInstance("SHA-256")
                    .digest(wire.getBytes(java.nio.charset.StandardCharsets.UTF_8)));
    return (problems.isEmpty() ? "ok" : String.join(",", problems))
        + " "
        + centers
        + " "
        + donors
        + " "
        + features
        + " "
        + hydrogens
        + " "
        + hmax
        + " "
        + amax
        + " "
        + gmax
        + " "
        + ppmax
        + " "
        + dmax
        + " "
        + source.getStereoCenterCount()
        + " "
        + residual
        + " "
        + maxRatio
        + " "
        + digest;
  }

  public static void main(String[] args) throws Exception {
    var rows = Files.readString(Path.of(args[0])).split("\\$\\$\\$\\$\n");
    for (String r : rows) {
      int end = r.indexOf('\n');
      String key = r.substring(0, end);
      var m = new StereoMolecule();
      if (!new MolfileParser().parse(m, r.substring(end + 1))) throw new RuntimeException("parse");
      m.ensureHelperArrays(Molecule.cHelperCIP);
      for (String mode : List.of("direct", "conf", "canonical", "Hswap", "two")) {
        System.out.println(key + " " + mode + " " + check(m, mode));
      }
    }
  }
}
