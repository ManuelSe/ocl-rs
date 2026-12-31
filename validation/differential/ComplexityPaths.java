import com.actelion.research.chem.*;
import com.actelion.research.chem.properties.complexity.*;

/** Public facade check. Run separately with a large heap because the generator preallocates its work space. */
public class ComplexityPaths {
    private static final int[] HELPERS = {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP};

    // A k-bond path corresponds to k+1 consecutive letters, modulo reversal.
    // Counts for CCCN(C...)O paths with 8..15 bonds are 3,4,4 and then 5 at k=4.
    private static double expected(int n) {
        double slope = Math.log(4.0 / 3) / 2;
        double area = Math.log(Math.log(12) / 2);
        if (n < 12) return area * 2 / n * slope;
        return (area + Math.log(Math.log(4)) + Math.log(Math.log(20) / 2)) * 4 / n * slope;
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 1 || !java.util.Set.of("pin", "generator", "corrected").contains(args[0]))
            throw new IllegalArgumentException("expected pin, generator or corrected");
        var calculator = new MolecularComplexityCalculator();
        for (int helper : HELPERS) {
            for (int n = 0; n <= 15; n++) {
                String chain = n < 4 ? "C".repeat(n) + "O" : "CCCN" + "C".repeat(n - 4) + "O";
                for (String path : new String[]{chain, new StringBuilder(chain).reverse().toString()}) {
                    var m = new SmilesParser().parseMolecule(path);
                    m.ensureHelperArrays(helper);
                    if (m.getBonds() != n) throw new AssertionError(path);
                    boolean fails = n > 0 && n < 4 && args[0].equals("pin");
                    double score;
                    try {
                        score = calculator.calculate(m);
                    } catch (RuntimeException e) {
                        if (!fails || !"Fragments have to be generated first. Call generateFragments().".equals(e.getMessage()))
                            throw e;
                        System.out.println(helper + "\t" + path + "\tno fragments");
                        continue;
                    }
                    if (fails) throw new AssertionError(path);
                    if (n < 8 && args[0].equals("corrected") || n == 0) {
                        if (!Double.isNaN(score)) throw new AssertionError(path);
                    } else {
                        double value = n >= 8 ? expected(n) : n < 5 ? 0 : -10000 * Math.log(Math.log(12) / 2) * 2 / n;
                        if (!(Math.abs(value - score) <= (n >= 8 ? 1e-15 : 1e-12)))
                            throw new AssertionError(path + " expected " + value + " got " + score);
                    }
                    System.out.println(helper + "\t" + path + "\t" + Double.toHexString(score));
                }
            }
        }
    }
}
