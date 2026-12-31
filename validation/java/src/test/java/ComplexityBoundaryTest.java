import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.properties.complexity.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ComplexityBoundaryTest {
    private static final boolean PIN = true;

    private static SummaryFragments summary(String path, int helper, int... counts) {
        var m = new SmilesParser().parseMolecule(path);
        m.ensureHelperArrays(helper);
        int bonds = path.length() - 1;
        assertEquals(bonds, m.getBonds());
        assertEquals(counts.length, ObjectiveExhaustiveStatistics.getNeededNumberOfBondsInFragment(m));
        List<ModelExhaustiveStatistics> rows = new ArrayList<>();
        for (int k = counts.length; k > 0; k--) {
            Set<String> words = new HashSet<>();
            for (int start = 0; start + k < path.length(); start++) {
                String word = path.substring(start, start + k + 1);
                String reversed = new StringBuilder(word).reverse().toString();
                words.add(word.compareTo(reversed) < 0 ? word : reversed);
            }
            assertEquals(counts[k - 1], words.size());
            rows.add(new ModelExhaustiveStatistics(k, path.length() - k, words.size(), k / (double) bonds));
        }
        return new SummaryFragments(new ResultFragmentsStatistic(m, rows));
    }

    @Test
    void incompleteWindow() {
        for (int helper : List.of(Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP)) {
            for (String path : List.of("CCCNCO", "OCNCCC", "CCCNCCO", "CCCNCCCO")) {
                var s = summary(path, helper, 3, 4);
                double area = Math.log(Math.log(12) / 2);
                double expected = PIN ? -10000 * area * (2.0 / (path.length() - 1)) : Double.NaN;
                assertEquals(expected, s.getComplexityScore(), 1e-12);
                assertEquals(PIN ? -10000 : Double.NaN, s.getMaximumSlope());
                assertEquals(0, s.getNumBondsAtMaxSlope());
                assertEquals(2, s.getNumBondsAtMaximumFrequency());
                assertEquals(1, s.getRatioNonSymmetricAtoms());
            }
            for (var s : List.of(summary("CCCO", helper, 2), summary("CCCNO", helper, 3, 3))) {
                assertEquals(PIN ? -0.0 : Double.NaN, s.getComplexityScore());
                assertEquals(PIN ? -10000 : Double.NaN, s.getMaximumSlope());
                assertEquals(1, s.getNumBondsAtMaximumFrequency());
            }
        }
    }

    @Test
    void fittedWindow() {
        // The 3-point least squares slope is half the difference of the endpoint logs.
        double slope = Math.log(4.0 / 3) / 2;
        double area = Math.log(Math.log(12) / 2);
        for (int n = 8; n <= 15; n++) {
            String chain = "CCCN" + "C".repeat(n - 4) + "O";
            for (String path : List.of(chain, new StringBuilder(chain).reverse().toString())) {
                int[] counts = n < 12 ? new int[]{3, 4, 4} : new int[]{3, 4, 4, 5};
                var s = summary(path, Molecule.cHelperCIP, counts);
                assertEquals(2, s.getNumBondsAtMaxSlope());
                assertEquals(slope, s.getMaximumSlope(), 1e-15);
                int peak = n < 12 ? 2 : 4;
                double integral = n < 12 ? area : area + Math.log(Math.log(4)) + Math.log(Math.log(20) / 2);
                assertEquals(peak, s.getNumBondsAtMaximumFrequency());
                assertEquals(integral * peak / n * slope, s.getComplexityScore(), 1e-15);
            }
        }
    }
}
