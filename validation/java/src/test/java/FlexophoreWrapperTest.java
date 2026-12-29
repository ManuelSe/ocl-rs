import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.*;
import com.actelion.research.chem.descriptor.flexophore.example.MatchFlexophoreNodesMain;
import com.actelion.research.chem.descriptor.flexophore.generator.FlexophoreCreateFunctions;
import com.actelion.research.util.datamodel.IDCodeCoord;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class FlexophoreWrapperTest {
  private static StereoMolecule mol(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  private static void ends(MolDistHistViz descriptor, StereoMolecule graph) {
    assertNotNull(descriptor);
    assertEquals(2, descriptor.getNumPPNodes());
    Set<Integer> elements = new HashSet<>();
    for (PPNodeViz point : descriptor.getNodes()) {
      int[] ids = point.getArrayIndexOriginalAtoms();
      assertEquals(1, ids.length);
      int element = graph.getAtomicNo(ids[0]);
      assertTrue(elements.add(element));
      IPPNode node = point;
      assertTrue(node.hasHeteroAtom());
      assertEquals(1, node.getInteractionTypeCount());
      assertEquals(element, node.getInteractionType(0) & 127);
    }
    assertEquals(Set.of(7, 8), elements);
    byte[] h = descriptor.getDistHist(0, 1);
    assertArrayEquals(h, descriptor.getDistHist(1, 0));
    assertEquals(80, h.length);
    int total = 0;
    for (int i = 0; i < h.length; i++) {
      assertTrue(h[i] >= 0);
      // Three single bonds span less than 6 angstroms, even when collinear.
      if (i >= 12) assertEquals(0, h[i]);
      total += h[i];
    }
    assertTrue(total > 0);
  }

  @Test
  void idAndCoordinates() throws Exception {
    Canonizer can = new Canonizer(mol("NCCO"));
    String id = can.getIDCode(), coords = can.getEncodedCoordinates();
    assertFalse(coords.isEmpty());
    StereoMolecule canonical = new IDCodeParser().getCompactMolecule(id);
    ends(FlexophoreCreateFunctions.create(id), canonical);
    ends(FlexophoreCreateFunctions.create(id, null), canonical);
    ends(FlexophoreCreateFunctions.create(id, coords), canonical);
    ends(FlexophoreCreateFunctions.create(new IDCodeCoord(id, coords)), canonical);
    StereoMolecule salt = mol("NCCO.[Na+]");
    assertEquals(5, salt.getAllAtoms());
    MolDistHistViz parent = FlexophoreCreateFunctions.createDescriptor(salt);
    assertEquals(4, salt.getAllAtoms());
    assertEquals(id, salt.getIDCode());
    ends(parent, salt);
  }

  @Test
  void interfaceMatch() {
    String id = mol("Nc1ccc(O)cc1").getIDCode();
    IDCodeParser parser = new IDCodeParser();
    DescriptorHandlerFlexophore handler = new DescriptorHandlerFlexophore();
    IDescriptorHandlerFlexophore via = handler;
    var objective = (ObjectiveBlurFlexophoreHardMatchUncovered) via.getObjectiveCompleteGraph();
    assertSame(handler.getObjectiveCompleteGraph(), objective);
    String settings = objective.toStringParameter();
    assertTrue(settings.contains("histogram similarity 0.15"));
    assertTrue(settings.contains("thresh node similarity start 0.9,"));
    assertTrue(settings.contains("hard thresh multiplicative, threshold=0.89"));
    MolDistHistViz base = MatchFlexophoreNodesMain.create(parser, handler, id);
    StereoMolecule m = parser.getCompactMolecule(id);
    MolDistHistViz query = via.createVisualDescriptor(m);
    assertEquals(3, base.getNumPPNodes());
    assertEquals(3, query.getNumPPNodes());
    ModelSolutionSimilarity match = via.getBestMatch(base, query);
    assertNotNull(match);
    assertEquals(3, match.getSizeHeap());
    assertEquals(1, match.getSimilarity(), 1e-6);
    Set<Integer> targets = new HashSet<>();
    Set<Integer> singletons = new HashSet<>();
    for (int row = 0; row < 3; row++) {
      int q = match.getIndexQueryFromHeap(row), b = match.getIndexBaseFromHeap(row);
      assertTrue(targets.add(b));
      assertEquals(1, match.getSimilarityNode(q), 1e-6);
      Set<Integer> atoms = query.getNode(q).getIndexOriginalAtoms();
      assertEquals(atoms, base.getNode(b).getIndexOriginalAtoms());
      if (atoms.size() == 1) singletons.add(m.getAtomicNo(atoms.iterator().next()));
      else assertEquals(Set.of(0, 1, 2, 3, 4, 5, 6, 7), atoms);
    }
    assertEquals(Set.of(7, 8), singletons);
  }

  @Test
  void pairOutput() {
    String id = mol("Nc1ccc(O)cc1").getIDCode();
    PrintStream saved = System.out;
    ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    try (PrintStream out = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
      System.setOut(out);
      MatchFlexophoreNodesMain.pairMatch(id, id);
    } finally {
      System.setOut(saved);
    }
    var lines = bytes.toString(StandardCharsets.UTF_8).lines().toList();
    assertTrue(lines.contains("Num pp nodes base 3"));
    assertTrue(lines.contains("Num pp nodes query 3"));
    assertEquals(
        3, Collections.frequency(lines, "Node similarity 1.000, histogram similarity 1.000."));
    assertTrue(lines.contains("Un-normalized similarity 1.000"));
  }

  @Test
  void nodeUnionAndCopies() {
    PPNode mixed = new PPNode();
    mixed.add(392);
    mixed.add(390);
    mixed.add(390);
    PPNode nitrogenAndOxygen = new PPNode();
    nitrogenAndOxygen.add(391);
    nitrogenAndOxygen.add(392);
    mixed.addAtoms(nitrogenAndOxygen);
    mixed.sortInteractionTypes();
    assertEquals("(390*2,391,392)", mixed.toString());
    mixed.realize();
    PPNodeViz original = new PPNodeViz(mixed);
    original.addIndexOriginalAtom(3);
    PPNodeViz copy = new PPNodeViz(original);
    copy.addIndexOriginalAtom(4);
    assertEquals(Set.of(3), original.getIndexOriginalAtoms());
    assertEquals(Set.of(3, 4), copy.getIndexOriginalAtoms());
    IPPNodeSimilarity metric = new PPNodeSimilarity(-1, 1);
    metric.setVerbose(false);
    assertEquals(1, metric.getSimilarity(original, copy), 1e-12);
  }

  @Test
  void indexedEdges() {
    DistHist graph = new DistHist(3);
    StringBuilder expected = new StringBuilder();
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++) {
        byte[] histogram = new byte[80];
        histogram[i + j] = 100;
        graph.setDistHist(j, i, histogram);
        expected.append(i + "\t" + j + "\t[" + Arrays.toString(histogram) + "]\n");
      }
    assertEquals(expected.toString(), graph.toStringHistsIndexed());
  }

  @Test
  void palette() {
    int[] predefined = FlexophoreAtomContributionColors.createDiverseColorList(16);
    assertEquals(16, predefined.length);
    assertEquals(0x004900FF, predefined[0]);
    int[] odd = FlexophoreAtomContributionColors.createDiverseColorList(17);
    int[] even = FlexophoreAtomContributionColors.createDiverseColorList(18);
    assertEquals(17, odd.length);
    assertEquals(18, even.length);
    assertArrayEquals(odd, Arrays.copyOf(even, 17));
    assertEquals(0xFFCC0000, even[0]);
    assertEquals(18, Arrays.stream(even).distinct().count());
  }
}
