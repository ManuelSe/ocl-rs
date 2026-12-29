import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import java.nio.file.*;
import java.util.*;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Replays rigid PheSA alignments from a supplied record directory or generates a new panel. */
class ShapeTransfer {
  private static final String[] PANEL = {
    "c1ccc(C(=O)N)cc1", "C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", "N[C@@H](CO)C(=O)O"
  };

  private static void check(boolean ok, String label) {
    if (!ok) throw new AssertionError(label);
  }

  private static double[] lengths(StereoMolecule mol) {
    mol.ensureHelperArrays(Molecule.cHelperNeighbours);
    double[] ds = new double[mol.getAllBonds()];
    for (int b = 0; b < ds.length; b++)
      ds[b] =
          mol.getAtomCoordinates(mol.getBondAtom(0, b))
              .distance(mol.getAtomCoordinates(mol.getBondAtom(1, b)));
    Arrays.sort(ds);
    return ds;
  }

  private static double drift(double[] before, StereoMolecule after) {
    double[] now = lengths(after);
    check(now.length == before.length, "bond count");
    double max = 0;
    for (int i = 0; i < now.length; i++) max = Math.max(max, Math.abs(before[i] - now[i]));
    return max;
  }

  // The only carbon attached to a nitrogen, hydrogen and two carbons is the alpha carbon.
  // Distinguish the acid carbon by the number of oxygen neighbors.
  private static double orientation(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.getAtomicNo(i) == 6 && m.getAllConnAtoms(i) == 4) {
        int n = -1, acid = -1, side = -1;
        for (int k = 0; k < m.getConnAtoms(i); k++) {
          int j = m.getConnAtom(i, k);
          if (m.getAtomicNo(j) == 7) n = j;
          if (m.getAtomicNo(j) == 6) {
            int oxygens = 0;
            for (int l = 0; l < m.getConnAtoms(j); l++)
              if (m.getAtomicNo(m.getConnAtom(j, l)) == 8) oxygens++;
            if (oxygens == 2) acid = j;
            else side = j;
          }
        }
        if (n >= 0 && acid >= 0 && side >= 0) {
          Coordinates origin = m.getAtomCoordinates(i);
          Coordinates a = m.getAtomCoordinates(n).subC(origin),
              b = m.getAtomCoordinates(acid).subC(origin),
              c = m.getAtomCoordinates(side).subC(origin);
          return a.x * (b.y * c.z - b.z * c.y)
              - a.y * (b.x * c.z - b.z * c.x)
              + a.z * (b.x * c.y - b.y * c.x);
        }
      }
    throw new AssertionError("missing alpha carbon");
  }

  public static void main(String[] args) throws Exception {
    boolean write = args[0].equals("write");
    Path dir = Path.of(args[1]);
    if (write) Files.createDirectory(dir);
    else
      check(
          args[0].equals("read") && Set.of("legacy", "corrected").contains(args[2]),
          "read directory legacy|corrected");
    double firstSign = 0;
    for (int index = 0; index < PANEL.length; index++)
      for (boolean supplied : new boolean[] {false, true}) {
        String label = index + (supplied ? "-set" : "-single");
        var handler = new DescriptorHandlerShape(true);
        var m = new SmilesParser().parseMolecule(PANEL[index]);
        var x = new ConformerGenerator(4209, null, false).getOneConformer(m).toMolecule();
        double[] source = lengths(x);
        var set = new ConformerSet();
        set.add(new Conformer(x));
        var in = supplied ? handler.createDescriptor(set) : handler.createDescriptor(x);
        check(
            !handler.calculationFailed(in) && drift(source, in.getConformer(0)) < 1e-8,
            label + " preparation");
        Path file = dir.resolve(label);
        if (write) {
          String text = handler.encode(in);
          check(
              text.equals(handler.encode(in)) && drift(source, in.getConformer(0)) < 1e-8,
              label + " mutation");
          Files.writeString(file, text, StandardOpenOption.CREATE_NEW);
          continue;
        }
        var out = handler.decode(Files.readAllBytes(file));
        check(!handler.calculationFailed(out), label + " decode");
        double decoded = drift(source, out.getConformer(0));
        float similarity = handler.getSimilarity(in, out);
        var aligned = handler.getPreviousAlignment();
        check(drift(source, aligned[0]) < 1e-8, label + " query geometry");
        double fit = drift(source, aligned[1]);
        boolean damaged = supplied && args[2].equals("legacy");
        check(
            damaged ? decoded > .5 && fit > .5 : decoded < .004 && fit < .004,
            label + " fit geometry " + fit);
        double sign = 0;
        if (index > 0) {
          sign = orientation(x);
          check(Math.abs(sign) > 1, "near-planar input");
          if (index == 1) firstSign = sign;
          if (index == 2) check(firstSign * sign < 0, "enantiomer control");
          if (!damaged) check(sign * orientation(aligned[1]) > 0, label + " orientation");
        }
        System.out.printf(
            Locale.ROOT,
            "%s score %.4f max-bond %.4f -> %.4f drift %.5f orientation %.3f -> %.3f%n",
            label,
            similarity,
            source[source.length - 1],
            lengths(aligned[1])[source.length - 1],
            fit,
            sign,
            index == 0 ? 0 : orientation(aligned[1]));
      }
  }
}
