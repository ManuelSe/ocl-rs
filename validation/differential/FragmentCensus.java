import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.properties.complexity.ModelExhaustiveStatistics;
import com.actelion.research.chem.properties.complexity.ResultFragmentsStatistic;
import com.actelion.research.chem.properties.complexity.SummaryFragments;
import java.util.*;

/** Synthetic linear graphs. No stereochemical labels, charges or multiple bonds. */
public class FragmentCensus {
    private static int distinct(String s, int k) {
        Set<String> canonical = new HashSet<>();
        for (int i = 0; i + k < s.length(); ++i) {
            String forward = s.substring(i, i+k+1);
            String reverse = new StringBuilder(forward).reverse().toString();
            canonical.add(forward.compareTo(reverse) < 0 ? forward : reverse);
        }
        return canonical.size();
    }

    public static void main(String[] args) {
        if (args.length != 1 || !(args[0].equals("original") || args[0].equals("corrected")))
            throw new IllegalArgumentException("Choose original or corrected");
        boolean original = args[0].equals("original");
        int cases = 0, missed = 0, wrongPeak = 0, negativeZeros = 0;
        for (int n = 4; n <= 12; n++) {
            for (int bits = 0; bits < 1 << n; bits++) {
                String path = Integer.toBinaryString(bits | (1 << n)).substring(1)
                        .replace('0', 'C').replace('1', 'N');
                List<Integer> counts = new ArrayList<>();
                List<ModelExhaustiveStatistics> rows = new ArrayList<>();
                for (int k = 1; k < n; k++) {
                    int unique = distinct(path,k);
                    rows.add(new ModelExhaustiveStatistics(k,n-k,unique,(double) k / (n-1)));
                    counts.add(unique);
                }
                int peak = counts.indexOf(Collections.max(counts)) + 1;
                int sum = counts.subList(0,peak).stream().mapToInt(Integer::intValue).sum();
                Collections.shuffle(rows, new Random(bits));
                var mol = new SmilesParser().parseMolecule(path);
                var result = new SummaryFragments(new ResultFragmentsStatistic(mol, rows));
                int actual = result.getNumBondsAtMaximumFrequency();
                double score = result.getComplexityScore();
                if (result.getSumFragsUntilMaximumFrequency() != sum) missed++;
                if (actual != peak || result.getRatioUsedBondsUpToMaxFreq() != (double) peak/(n-1))
                    wrongPeak++;
                // Three consecutive, evenly spaced points have slope (last - first) / 2.
                boolean decreasing = true;
                for (int i = 2; i < counts.size(); i++)
                    decreasing &= counts.get(i) < counts.get(i-2);
                boolean uniform = Collections.max(counts) == 1;
                if (Double.compare(score,-0.0) == 0) negativeZeros++;
                if (score == 0 && (Double.compare(score,-0.0) == 0)
                        != (decreasing || (original && uniform)))
                    throw new AssertionError(path);
                System.out.printf(Locale.ROOT,"%s %a %a %d %a%n", path, score,
                        result.getMaximumSlope(),result.getNumBondsAtMaxSlope(),
                        result.getRatioNonSymmetricAtoms());
                cases++;
            }
        }
        System.err.printf("%d chains, %d incorrect totals, %d peak errors, %d negative zeros%n",
                cases,missed,wrongPeak,negativeZeros);
        if (cases != 8176 || missed != (original ? 3036 : 0)
                || wrongPeak != (original ? 18 : 0) || negativeZeros != (original ? 50 : 32))
            throw new AssertionError("unexpected fragment census");
    }
}
