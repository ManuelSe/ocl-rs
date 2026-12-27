import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.properties.complexity.ModelExhaustiveStatistics;
import com.actelion.research.chem.properties.complexity.ResultFragmentsStatistic;
import com.actelion.research.chem.properties.complexity.SummaryFragments;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class FragmentPeakTest {
    private static final boolean PIN = true;

    // Every connected k-edge subgraph of a path is a substring, modulo reversal.
    private static List<ModelExhaustiveStatistics> rows(String path) {
        List<ModelExhaustiveStatistics> rows = new ArrayList<>();
        for (int k = 1; k < path.length(); k++) {
            Set<String> seen = new HashSet<>();
            for (int i = 0; i + k < path.length(); i++) {
                String s = path.substring(i, i + k + 1);
                String reversed = new StringBuilder(s).reverse().toString();
                seen.add(s.compareTo(reversed) < 0 ? s : reversed);
            }
            rows.add(new ModelExhaustiveStatistics(k, path.length() - k,
                    seen.size(), (double) k / (path.length() - 1)));
        }
        return rows;
    }

    private static StereoMolecule molecule(String path) {
        return new SmilesParser().parseMolecule(path);
    }

    private static SummaryFragments summary(String path, List<ModelExhaustiveStatistics> rows) {
        return new SummaryFragments(new ResultFragmentsStatistic(molecule(path), rows));
    }

    @Test
    void plateau() {
        for (String path : List.of("CCCCNNC", "CNNCCCC")) {
            List<ModelExhaustiveStatistics> counts = rows(path);
            assertArrayEquals(new int[]{3,3,4,3,2,1},
                    counts.stream().mapToInt(ModelExhaustiveStatistics::getUnique).toArray());
            Collections.reverse(counts);
            SummaryFragments summary = summary(path, counts);
            assertEquals(3, summary.getNumBondsAtMaximumFrequency());
            assertEquals(PIN ? 7 : 10, summary.getSumFragsUntilMaximumFrequency());
            assertEquals(0.5, summary.getRatioUsedBondsUpToMaxFreq());
            assertEquals(2, summary.getNumBondsAtMaxSlope());
            double slope = Math.log(4.0 / 3) / 2;
            assertEquals(slope, summary.getMaximumSlope(), 1e-15);
            double area = Math.log(Math.log(3)) + Math.log(Math.log(12) / 2);
            assertEquals(1, summary.getRatioNonSymmetricAtoms());
            assertEquals(0.5 * slope * area, summary.getComplexityScore(), 1e-15);
        }
    }

    @Test
    void uniform() {
        String s = "CCCCCCC";
        SummaryFragments summary = summary(s, rows(s));
        assertEquals(PIN ? -1 : 1, summary.getNumBondsAtMaximumFrequency());
        assertEquals(PIN ? 0 : 1, summary.getSumFragsUntilMaximumFrequency());
        assertEquals((PIN ? -1 : 1) / 6.0, summary.getRatioUsedBondsUpToMaxFreq());
        assertEquals(4.0/7, summary.getRatioNonSymmetricAtoms(), 1e-15);
        assertEquals(PIN ? -0.0 : 0.0, summary.getComplexityScore());
    }

    @Test
    void earlierTie() {
        String path = "CCCCO";
        StereoMolecule m = molecule(path);
        List<ModelExhaustiveStatistics> counts = rows(path);
        Collections.rotate(counts, 2);
        ResultFragmentsStatistic r = new ResultFragmentsStatistic(m, counts);
        assertNull(r.getName());
        r.setName(path);
        assertEquals(path, r.getName());
        assertSame(counts, r.getExhaustiveStatistics());
        assertSame(m, r.getMol());
        assertEquals(5, r.getAtoms());
        assertEquals(4, r.getBonds());
        SummaryFragments s = new SummaryFragments(r);
        assertSame(m, s.getMol());
        assertEquals(5, s.getAtomsMolecule());
        assertEquals(4, s.getBondsMolecule());
        assertEquals(1, s.getNumBondsAtMaximumFrequency());
        assertEquals(2, s.getSumFragsUntilMaximumFrequency());
        assertEquals(.25, s.getRatioUsedBondsUpToMaxFreq());
        for (int j = 0; j < 4; j++) {
            ModelExhaustiveStatistics row = counts.get(j);
            assertEquals(j + 1, row.getNumBondsInFragment());
            assertEquals(4 - j, row.getFragments());
            assertEquals((j+1)/4.0, row.getRatioCoveredBonds());
        }
        assertEquals(List.of("Atoms", "Bonds", "SumUniqueFragmentsUntilMaxFrags",
                "NumBondsAtMaxFreq", "NumBondsAtMaxSlope", "MaxSlope",
                "RatioUsedBondsUpToMaxFreq", "RatioNonSymmetricAtoms", "Complexity"),
                SummaryFragments.getHeaderTags());
        SummaryFragments.getHeaderTags().clear();
        assertEquals(9, SummaryFragments.getHeaderTags().size());
    }

    @Test
    void integration() {
        int[] x = {1,3,4,5,7};
        double[] y = {3,1,0,4,2};
        int[] areas = {4,1,2,6}; // trapezoids clipped to a minimum area of one
        double expected = 0;
        for (int i = 0; i < x.length; i++) {
            if (i > 0) expected += Math.log(areas[i-1]);
            assertEquals(expected, SummaryFragments.getIntegratedAreaWeighted(x,y,i), 1e-15);
        }
    }
}
