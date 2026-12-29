import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorParallizer;
import com.actelion.research.chem.properties.complexity.ExhaustiveFragmentsStatistics;
import com.actelion.research.chem.properties.complexity.UniqueFragmentEstimator;
import com.actelion.research.util.Pipeline;
import java.util.HashSet;
import java.util.List;

/** Optional large-heap integration probe. Run one mode per bounded JVM. */
class FragmentWorkers {
  private static StereoMolecule mol(String s) {
    StereoMolecule m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static void require(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  public static void main(String[] args) throws Exception {
    if (Runtime.getRuntime().availableProcessors() != 2)
      throw new IllegalStateException("Use -XX:ActiveProcessorCount=2");
    switch (args[0]) {
      case "defaults" -> {
        var stats = new ExhaustiveFragmentsStatistics(128);
        require(stats.getMaximumNumberBondsInMolecule() == 128 && stats.getLiLiIdCode() == null);
        require(stats.create(mol("C"), 1).getExhaustiveStatistics().get(0).getUnique() == 0);
        var estimator = new UniqueFragmentEstimator();
        estimator.set(mol("CCCCCC"), 4);
        estimator.generateFragments();
        for (int k = 1; k <= 4; k++) require(estimator.get(k).size() == 6 - k);
        require(!estimator.isCapacityLimitBreakes());
        System.out.println("defaults passed: empty row and four alkane windows");
      }
      case "parallel" -> {
        var generator = new ExhaustiveFragmentGeneratorParallizer(128);
        var input = new Pipeline<>(List.of(mol("CCCC"), mol("CCCCC"), mol("C1CC1")));
        generator.process(input, 2, false, false);
        require(input.wereAllDataFetched());
        var fragments = generator.getFragmentList();
        require(fragments.size() == 2);
        var sizes = new HashSet<Integer>();
        for (var f : fragments) {
          int size = f.getSize();
          require(sizes.add(size) && f.getMol().getBonds() == size);
          require(f.getFrequencyOnePerMol() == 2);
          // Ring cleavage is disabled. Chains of lengths four and five contribute 4-k and 5-k
          // paths.
          require(f.getFrequencySumAll() == 9 - 2 * size);
        }
        require(sizes.containsAll(List.of(1, 2)));
        System.out.println(
            "parallel passed: 7 and 5 occurrences across two chains, zero from ring");
      }
      case "statistics" -> {
        var engine = new ExhaustiveFragmentsStatistics(128, 2, 5000);
        engine.setCollectFragmentIdCodes(true);
        for (String s : List.of("COCCC", "CCCCC", "CCCOC")) {
          var m = mol(s);
          var result = engine.create(m, 3);
          require(
              result.getMol() != m && result.getBonds() == 4 && !engine.isCapacityLimitBreakes());
          var stats = result.getExhaustiveStatistics();
          require(stats.size() == 3);
          for (int i = 0; i < 3; i++) {
            var row = stats.get(i);
            int n = s.equals("CCCCC") ? 1 : new int[] {2, 3, 2}[i];
            require(row.getNumBondsInFragment() == i + 1 && row.getFragments() == 4 - i);
            require(row.getUnique() == n && row.getRatioCoveredBonds() == (i + 1) / 4.0);
            var ids = engine.getLiLiIdCode().get(i + 1);
            require(ids.size() == n && new HashSet<>(ids).size() == n);
          }
        }
        System.out.println(
            "statistics passed: nine rows and collected IDs across two orientations and an alkane");
      }
      default -> throw new IllegalArgumentException("Use defaults, parallel or statistics");
    }
  }
}
