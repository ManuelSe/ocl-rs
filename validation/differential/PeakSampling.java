import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.conf.TorsionDB;
import java.util.*;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Check downstream use of a peak straddling zero in a small acid and ester. */
public final class PeakSampling {
  static final String CORE = "gNy`JDTfzZjfPzt\\moFD";

  static void check(boolean condition) {
    if (!condition) throw new IllegalStateException();
  }

  public static void main(String[] args) throws Exception {
    boolean fixed =
        switch (args[0]) {
          case "before" -> false;
          case "after" -> true;
          default -> throw new IllegalArgumentException();
        };
    for (String tail : List.of("O", "OC"))
      for (boolean mirror : new boolean[] {false, true})
        for (int mode = 1; mode <= 4; mode++)
          for (int seed = 1; seed <= 32; seed++) {
            String smiles = "C[C" + (mirror ? "@@" : "@") + "](C(" + tail + ")=O)(N)O";
            var m = new StereoMolecule();
            new SmilesParser().parse(m, smiles);
            var generator = new ConformerGenerator(seed, null, false);
            check(generator.initializeConformers(m, mode, 400, false));
            check(generator.getPotentialConformerCount() == 5);
            var bonds = generator.getRotatableBonds();
            check(bonds.length == tail.length());
            var bond =
                Arrays.stream(bonds)
                    .filter(b -> (CORE + (mirror ? "<" : ">")).equals(b.getTorsionID()))
                    .findFirst()
                    .orElseThrow();
            short[] centers =
                mirror ? new short[] {19, 96, 232, 268, 352} : new short[] {1, 17, 56, 106, 183};
            check(Arrays.equals(centers, bond.getDefaultTorsions()));
            short[] first =
                mirror ? new short[] {-4, 30} : fixed ? new short[] {-14, 14} : new short[] {5, 5};
            check(Arrays.equals(first, bond.getDefaultTorsionRanges()[0]));
            Set<Integer> seen = new HashSet<>();
            var row = new StringBuilder(smiles + " " + mode + " " + seed);
            for (var c = generator.getNextConformer();
                c != null;
                c = generator.getNextConformer()) {
              double alpha =
                  Math.toDegrees(TorsionDB.calculateTorsionExtended(c, bond.getTorsionAtoms()));
              check(Double.isFinite(alpha));
              check(seen.add(Math.floorMod((int) Math.round(alpha), 360)) && seen.size() <= 5);
              row.append(' ').append(Double.toHexString(alpha));
              for (int i = 0; i < c.getMolecule().getAllAtoms(); i++) {
                var p = c.getCoordinates(i);
                for (double x : new double[] {p.x, p.y, p.z}) {
                  check(Double.isFinite(x));
                  row.append(' ').append(Double.toHexString(x));
                }
              }
            }
            check(seen.size() == 5);
            for (int a : centers) check(seen.contains(a));
            System.out.println(row);
          }
  }
}
