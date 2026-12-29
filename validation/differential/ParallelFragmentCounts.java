import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorParallizer;
import com.actelion.research.util.Pipeline;
import java.util.*;

class ParallelFragmentCounts {
  private record Counts(int molecules, int occurrences) {}

  private static String classify(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int atoms = m.getAtoms(), bonds = m.getBonds(), oxygen = 0, ends = 0;
    if ((bonds != 1 && bonds != 2) || atoms != bonds + 1)
      throw new AssertionError("Unexpected size");
    for (int b = 0; b < bonds; b++)
      if (m.getBondOrder(b) != 1) throw new AssertionError("Unsaturated bond");
    for (int i = 0; i < atoms; i++) {
      if (m.getConnAtoms(i) == 1) ends++;
      if (m.getAtomCharge(i) != 0) throw new AssertionError("Charge");
      if (m.getAtomicNo(i) == 8 && m.getConnAtoms(i) == 1) oxygen++;
      else if (m.getAtomicNo(i) != 6) throw new AssertionError("Unexpected element or position");
    }
    if (ends != 2 || oxygen > 1) throw new AssertionError("Unexpected connectivity");
    return "C".repeat(atoms - oxygen) + "O".repeat(oxygen);
  }

  public static void main(String[] args) {
    if (Runtime.getRuntime().availableProcessors() > 2)
      throw new IllegalArgumentException("Use -XX:ActiveProcessorCount=2 to limit the worker pool");
    boolean cleave = Boolean.parseBoolean(args[0]);
    var parser = new SmilesParser();
    parser.setRandomSeed(84);
    List<StereoMolecule> input =
        List.of(
            parser.parseMolecule("CCCC"),
            parser.parseMolecule("CCCO"),
            parser.parseMolecule("C1CC1"));
    var pipeline = new Pipeline<>(input);
    var engine = new ExhaustiveFragmentGeneratorParallizer(128);
    if (!engine.getFragmentList().isEmpty()) throw new AssertionError("Unexpected initial results");
    engine.process(pipeline, 2, cleave, false);
    if (!pipeline.wereAllDataFetched() || pipeline.getPolled() != 3)
      throw new AssertionError("Input missing");
    Map<String, Counts> actual = new TreeMap<>();
    for (var fragment : engine.getFragmentList()) {
      String key = classify(fragment.getMol());
      if (fragment.getSize() != key.length() - 1) throw new AssertionError("Size");
      if (!fragment.getMol().isFragment()) key += "-all-atoms";
      if (actual.put(
              key, new Counts(fragment.getFrequencyOnePerMol(), fragment.getFrequencySumAll()))
          != null) throw new AssertionError("Duplicate path " + key);
    }
    Map<String, Counts> expected =
        new TreeMap<>(
            Map.of(
                "CC",
                cleave ? new Counts(3, 8) : new Counts(2, 5),
                "CCC",
                new Counts(2, 3),
                "CO",
                new Counts(1, 1),
                "CCO",
                new Counts(1, 1)));
    if (cleave) expected.put("CCC-all-atoms", new Counts(1, 3));
    if (!expected.equals(actual)) throw new AssertionError(actual.toString());
    System.out.println("Validated " + actual);
  }
}
