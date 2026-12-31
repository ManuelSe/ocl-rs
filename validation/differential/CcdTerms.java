import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import java.io.*;
import java.util.*;

public class CcdTerms {
  // The last term sees the unscaled gradient after every physical contribution.
  static final class Trace implements EnergyTerm {
    final List<double[]> frames = new ArrayList<>();

    public double getEnergy(double[] pos) {
      return 0;
    }

    public double getEnergy(double[] pos, StringBuilder detail, String id, boolean heavy) {
      return 0;
    }

    public void getGradient(double[] pos, double[] gradient) {
      frames.add(pos.clone());
      frames.add(gradient.clone());
    }

    void save(DataOutputStream out, int[] idx) throws IOException {
      out.writeInt(frames.size() / 2);
      for (double[] frame : frames)
        for (int a : idx) for (int d = 0; d < 3; d++) out.writeDouble(frame[3 * a + d]);
    }
  }

  static void relax(
      boolean trace, DataOutputStream out, StereoMolecule mol, int[] idx, double[] pos)
      throws IOException {
    out.writeBoolean(pos != null);
    if (pos == null) return;
    for (int mask = 0; mask < 3; mask++) {
      var copy = new StereoMolecule(mol);
      var ff = new ForceFieldMMFF94(copy, ForceFieldMMFF94.MMFF94);
      int count = mask == 0 ? 0 : mask == 1 ? copy.getAtoms() : copy.getAllAtoms();
      int[] fixed = java.util.stream.IntStream.range(0, count).toArray();
      if (mask != 0) ff.setFixedAtoms(fixed);
      double[] state = pos.clone(), gradient = new double[pos.length];
      ff.getState(state);
      if (!Arrays.equals(state, pos)) throw new AssertionError("start");
      out.writeInt(count);
      out.writeDouble(ff.getTotalEnergy());
      var log = trace ? new Trace() : null;
      if (trace) ff.addEnergyTerm(log);
      int status = ff.minimise();
      out.writeInt(status);
      ff.getState(state);
      out.writeDouble(ff.getTotalEnergy(state));
      ff.addGradient(gradient);
      if (trace) log.save(out, idx);
      for (int a : idx) {
        double[] site = {copy.getAtomX(a), copy.getAtomY(a), copy.getAtomZ(a)};
        for (int d = 0; d < 3; d++) {
          int k = 3 * a + d;
          if (site[d] != (status == 0 ? state : pos)[k]) throw new AssertionError("copy back");
          if (!Double.isFinite(gradient[k])) throw new AssertionError("gradient");
          out.writeDouble(state[k]);
        }
      }
    }
  }

  static void write(
      String mode,
      DataOutputStream out,
      Tables tables,
      String key,
      int[] z,
      double[][] xyz,
      int[][] bonds,
      boolean flip)
      throws IOException {
    int n = z.length;
    int[] source = new int[n], idx = new int[n];
    var mol = new StereoMolecule();
    double[] pos = new double[3 * n];
    for (int pass = 0; pass < 2; pass++) {
      for (int j = 0; j < n; j++) {
        int i = flip ? n - 1 - j : j;
        if ((z[i] == 1) != (pass == 1)) continue;
        int a = idx[i] = mol.addAtom(z[i]);
        source[a] = i;
        if (xyz != null) {
          mol.getAtomCoordinates(a).set(xyz[i][0], xyz[i][1], xyz[i][2]);
          System.arraycopy(xyz[i], 0, pos, 3 * a, 3);
        }
      }
    }
    for (int j = 0; j < bonds.length; j++) {
      int[] b = bonds[flip ? bonds.length - 1 - j : j];
      int type =
          b[2] == 1
              ? Molecule.cBondTypeSingle
              : b[2] == 2 ? Molecule.cBondTypeDouble : Molecule.cBondTypeTriple;
      mol.addBond(idx[b[flip ? 1 : 0]], idx[b[flip ? 0 : 1]], type);
    }
    mol.ensureHelperArrays(Molecule.cHelperCIP);
    var m = new MMFFMolecule(mol);
    if (m.getAllAtoms() != n || m.getAllBonds() != n - 1) throw new AssertionError(key);
    out.writeUTF(key);
    out.writeBoolean(flip);
    out.writeInt(n);
    for (int i = 0; i < n; i++) {
      int a = idx[i];
      if (m.getAtomicNo(a) != z[i]
          || m.getAtomCharge(a) != 0
          || m.getImplicitHydrogens(a) != 0
          || (xyz != null
              && (m.getAtomX(a) != xyz[i][0]
                  || m.getAtomY(a) != xyz[i][1]
                  || m.getAtomZ(a) != xyz[i][2]))) throw new AssertionError(key + " atom " + i);
      out.writeInt(m.getAtomType(a));
    }
    for (int[] b : bonds) {
      int j = m.getBond(idx[b[0]], idx[b[1]]);
      if (j < 0 || m.getBondOrder(j) != b[2]) throw new AssertionError(key + " bond");
    }

    switch (mode) {
      case "vdw" -> vdw(out, tables, m, source, idx, xyz == null ? null : pos);
      case "pair" -> pair(out, tables, m, source, idx, xyz == null ? null : pos);
      case "angle" -> angle(out, tables, m, source, idx, xyz == null ? null : pos);
      case "field", "field-s" -> field(out, mol, idx, xyz == null ? null : pos, fieldTable(mode));
      case "relax", "trace" -> relax(mode.equals("trace"), out, mol, idx, xyz == null ? null : pos);
      case "quartet" -> quartet(out, tables, m, source, idx, xyz == null ? null : pos);
      default -> throw new IllegalArgumentException(mode);
    }
  }

  static void vdw(
      DataOutputStream out, Tables tables, MMFFMolecule m, int[] source, int[] idx, double[] pos)
      throws IOException {
    out.writeBoolean(pos != null);
    if (pos == null) return;
    var sep = new Separation(m);
    for (int cutoff : new int[] {4, 100}) {
      var terms = VanDerWaals.findIn(tables, m, sep, cutoff);
      out.writeInt(cutoff);
      out.writeInt(terms.size());
      for (var term : terms) {
        out.writeInt(source[term.a1]);
        out.writeInt(source[term.a2]);
        out.writeDouble(term.rstar_ij);
        out.writeDouble(term.well_depth);
      }
      evaluate(out, pos, idx, terms);
    }
  }

  static void pair(
      DataOutputStream out, Tables tables, MMFFMolecule m, int[] source, int[] idx, double[] pos)
      throws IOException {
    var stretches = BondStretch.findIn(tables, m);
    out.writeInt(stretches.size());
    for (var t : stretches) {
      out.writeInt(source[t.a1]);
      out.writeInt(source[t.a2]);
      out.writeDouble(t.kb);
      out.writeDouble(t.r0);
    }
    out.writeBoolean(pos != null);
    if (pos == null) return;
    evaluate(out, pos, idx, stretches);
    var sep = new Separation(m);
    for (boolean local : new boolean[] {false, true}) {
      var terms =
          local
              ? Electrostatic.findIn(tables, m, sep, 4, true, 2)
              : Electrostatic.findIn(tables, m, sep);
      out.writeInt(terms.size());
      for (var t : terms) {
        out.writeInt(source[t.a1]);
        out.writeInt(source[t.a2]);
        out.writeBoolean(t.rel == Separation.Relation.ONE_FOUR);
        out.writeBoolean(t.distModel);
        out.writeDouble(t.charge_term);
      }
      evaluate(out, pos, idx, terms);
    }
  }

  static void angle(
      DataOutputStream out, Tables tables, MMFFMolecule m, int[] source, int[] idx, double[] pos)
      throws IOException {
    var angles = AngleBend.findIn(tables, m);
    out.writeInt(angles.size());
    for (var t : angles) {
      out.writeInt(source[t.a1]);
      out.writeInt(source[t.a2]);
      out.writeInt(source[t.a3]);
      out.writeBoolean(t.isLinear);
      out.writeDouble(t.ka);
      out.writeDouble(t.theta0);
    }
    var couplings = StretchBend.findIn(tables, m);
    out.writeInt(couplings.size());
    for (var t : couplings) {
      out.writeInt(source[t.a1]);
      out.writeInt(source[t.a2]);
      out.writeInt(source[t.a3]);
      out.writeDouble(t.theta0);
      out.writeDouble(t.r0i);
      out.writeDouble(t.r0k);
      out.writeDouble(t.kba_ijk);
      out.writeDouble(t.kba_kji);
    }
    out.writeBoolean(pos != null);
    if (pos == null) return;
    evaluate(out, pos, idx, angles);
    evaluate(out, pos, idx, couplings);
  }

  static void quartet(
      DataOutputStream out, Tables tables, MMFFMolecule m, int[] source, int[] idx, double[] pos)
      throws IOException {
    var torsions = TorsionAngle.findIn(tables, m);
    out.writeInt(torsions.size());
    for (var t : torsions) {
      out.writeInt(source[t.a1]);
      out.writeInt(source[t.a2]);
      out.writeInt(source[t.a3]);
      out.writeInt(source[t.a4]);
      out.writeDouble(t.v1);
      out.writeDouble(t.v2);
      out.writeDouble(t.v3);
    }
    var planes = OutOfPlane.findIn(tables, m);
    out.writeInt(planes.size());
    int seen = 0;
    for (int j = 0; j < m.getAllAtoms(); j++) {
      if (m.getAllConnAtoms(j) != 3) continue;
      for (int a = 0; a < 3; a++)
        for (int b = a + 1; b < 3; b++) {
          int i = m.getConnAtom(j, a), k = m.getConnAtom(j, b), l = m.getConnAtom(j, 3 - a - b);
          int count = 0;
          for (var term : planes) {
            if (!term.exactly(j, i, k, l)) continue;
            count++;
            seen++;
            out.writeInt(source[i]);
            out.writeInt(source[j]);
            out.writeInt(source[k]);
            out.writeInt(source[l]);
            out.writeDouble(term.getKoop());
          }
          if (count != 1) throw new AssertionError("assignment");
        }
    }
    if (seen != planes.size()) throw new AssertionError("unexpected plane");
    out.writeBoolean(pos != null);
    if (pos == null) return;
    evaluate(out, pos, idx, torsions);
    evaluate(out, pos, idx, planes);
  }

  static String fieldTable(String mode) {
    return mode.equals("field-s") ? ForceFieldMMFF94.MMFF94S : ForceFieldMMFF94.MMFF94;
  }

  static void field(
      DataOutputStream out, StereoMolecule mol, int[] idx, double[] pos, String variant)
      throws IOException {
    out.writeBoolean(pos != null);
    if (pos == null) return;
    for (boolean local : new boolean[] {false, true}) {
      ForceFieldMMFF94 ff =
          local
              ? new ForceFieldMMFF94(
                  mol,
                  variant,
                  Map.of(
                      "nonbonded cutoff",
                      4.0,
                      "dielectric model",
                      "distance",
                      "dielectric constant",
                      2.0))
              : new ForceFieldMMFF94(mol, variant);
      double[] state = new double[pos.length], g = state.clone();
      ff.getState(state);
      if (ff.size() != idx.length || !Arrays.equals(state, pos))
        throw new AssertionError("input coordinates");
      double e = ff.getTotalEnergy();
      if (e != ff.getTotalEnergy(state) || e != ff.getTotalEnergy(null, false))
        throw new AssertionError("energy accessors");
      out.writeDouble(e);
      out.writeDouble(ff.getTotalEnergy(null, true));
      out.writeDouble(ff.updateGradient());
      ff.addGradient(g);
      double[] doubled = g.clone();
      ff.addGradient(doubled);
      for (int a : idx)
        for (int d = 0; d < 3; d++) {
          int i = 3 * a + d;
          if (doubled[i] != 2 * g[i]) throw new AssertionError("gradient addition");
          out.writeDouble(g[i]);
        }
      if (!Arrays.equals(state, pos)) throw new AssertionError("argument mutated");
      ff.getState(state);
      if (!Arrays.equals(state, pos)) throw new AssertionError("state mutated");
    }
  }

  static void evaluate(
      DataOutputStream out, double[] pos, int[] idx, List<? extends EnergyTerm> terms)
      throws IOException {
    double total = 0, heavy = 0;
    double[] g = new double[pos.length];
    for (var term : terms) {
      total += term.getEnergy(pos);
      heavy += term.getEnergy(pos, null, null, true);
      term.getGradient(pos, g);
    }
    out.writeDouble(total);
    out.writeDouble(heavy);
    for (int a : idx) for (int k = 0; k < 3; k++) out.writeDouble(g[3 * a + k]);
  }

  public static void main(String[] args) throws Exception {
    var table = Tables.newMMFF94(fieldTable(args[2]));
    if (args[2].equals("field-s")
        || args[2].equals("field")
        || args[2].equals("relax")
        || args[2].equals("trace")) ForceFieldMMFF94.loadTable(fieldTable(args[2]), table);
    try (var in = new BufferedReader(new FileReader(args[0]));
        var out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(args[1])))) {
      for (String line; (line = in.readLine()) != null; ) {
        var tok = new StringTokenizer(line);
        String id = tok.nextToken();
        int n = Integer.parseInt(tok.nextToken());
        int[] z = new int[n];
        double[][] xyz = new double[n][3];
        boolean missing = false;
        for (int i = 0; i < n; i++) {
          z[i] = Integer.parseInt(tok.nextToken());
          for (int k = 0; k < 3; k++) {
            String token = tok.nextToken();
            if (token.equals("None")) missing = true;
            else xyz[i][k] = Double.parseDouble(token);
          }
        }
        int[][] bonds = new int[n - 1][3];
        for (int[] b : bonds) for (int i = 0; i < 3; i++) b[i] = Integer.parseInt(tok.nextToken());
        if (tok.hasMoreTokens()) throw new AssertionError(id);
        for (boolean flip : new boolean[] {false, true})
          write(args[2], out, table, id, z, missing ? null : xyz, bonds, flip);
      }
    }
  }
}
