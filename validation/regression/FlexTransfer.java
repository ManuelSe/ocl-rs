import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.*;
import java.nio.file.*;
import java.util.*;

/** Transfer tests for real coordinate-free records and synthetic distance distributions. */
class FlexTransfer {
  private static void check(boolean ok, String message) {
    if (!ok) throw new AssertionError(message);
  }

  // 100 artificial point pairs in half-angstrom bins; no claim of a physical conformer ensemble.
  private static byte[] profile(int occupied) {
    var a = new MultCoordFragIndex(new int[] {0});
    var b = new MultCoordFragIndex(new int[] {1});
    var expected = new byte[80];
    for (int i = 0; i < 100; i++) {
      int bin = 5 + i % occupied;
      a.addCoord(new Coordinates(0, 0, 0));
      b.addCoord(new Coordinates(.5 * bin + .25, 0, 0));
      expected[bin]++;
    }
    check(Arrays.equals(expected, MultCoordFragIndex.getDistHist(a, b)), "histogram normalization");
    return expected;
  }

  private static MolDistHist graph(String smiles, int count) throws Exception {
    var m = new Molecule3D(new SmilesParser().parseMolecule(smiles));
    m.ensureHelperArrays(Molecule.cHelperRings);
    var visual = new CreatorMolDistHistViz().createWithoutCoordinates(m);
    var graph = visual.getMolDistHist();
    int n = graph.getNumPPNodes();
    check(n >= 2, "too few nodes");
    int[][] ids = new int[n][];
    for (int i = 0; i < n; i++) {
      ids[i] = visual.getNode(i).getArrayIndexOriginalAtoms();
      for (int j = i + 1; j < n; j++) {
        byte[] ones = new byte[80];
        Arrays.fill(ones, (byte) 1);
        check(Arrays.equals(ones, graph.getDistHist(i, j)), "coordinate-free input");
        if (count != 80) graph.setDistHist(i, j, profile(count));
      }
    }
    graph.setNodeAtoms(ids);
    return graph;
  }

  private static boolean same(MolDistHist a, MolDistHist b) {
    if (a.getNumPPNodes() != b.getNumPPNodes()
        || !Arrays.deepEquals(a.getNodeAtoms(), b.getNodeAtoms())) return false;
    for (int i = 0; i < a.getNumPPNodes(); i++)
      if (!Arrays.equals(a.getNode(i).get(), b.getNode(i).get())) return false;
    for (int i = 0; i < a.getNumPPNodes(); i++)
      for (int j = 0; j < i; j++)
        if (!Arrays.equals(a.getDistHist(i, j), b.getDistHist(i, j))) return false;
    return true;
  }

  public static void main(String[] args) throws Exception {
    boolean write = args[0].equals("write");
    Path dir = Path.of(args[1]);
    if (write) Files.createDirectory(dir);
    else
      check(
          args[0].equals("read")
              && Set.of("legacy", "corrected").containsAll(List.of(args[2], args[3])),
          "read directory writer reader");
    var h = new DescriptorHandlerFlexophore();
    for (String smiles :
        new String[] {"NCCO", "NCCCOCCO", "NCCC(O)CCN", "NCCOC(=O)CCN", "NCCOC(=O)NCCc1ccccc1"})
      for (int count : new int[] {1, 63, 64, 65, 80}) {
        var g = graph(smiles, count);
        String label = smiles + "-" + count;
        Path file = dir.resolve(label);
        if (write) {
          Files.writeString(file, h.encode(g), StandardOpenOption.CREATE_NEW);
          continue;
        }
        var out = h.decode(Files.readString(file));
        var binary = h.decode(Files.readAllBytes(file));
        float before = h.getSimilarity(g, g), after = h.getSimilarity(g, out);
        check(before == 1, label + " control " + before);
        boolean legacyWrite = args[2].equals("legacy"), legacyRead = args[3].equals("legacy");
        boolean ok = count < 64 || (!legacyWrite && !legacyRead);
        boolean silent = count == 64 && legacyWrite;
        for (var copy : List.of(out, binary)) {
          if (ok) check(same(g, copy) && after == before, label + " loss");
          else if (silent)
            check(
                !h.calculationFailed(copy) && !same(g, copy) && Float.isNaN(after),
                label + " silent loss " + after);
          else
            check(h.calculationFailed(copy) && after == 0, label + " expected rejection " + after);
        }
        System.out.println(
            label + " failed=" + h.calculationFailed(out) + " score=" + before + " -> " + after);
      }
  }
}
