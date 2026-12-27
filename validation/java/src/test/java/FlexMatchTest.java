import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.*;
import com.actelion.research.chem.descriptor.flexophore.generator.CreatorMolDistHistViz;
import com.actelion.research.util.graph.complete.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexMatchTest {
  private static final boolean PIN = true;
  // Single sp3 interactions. The label is the element number plus (3 << 7).
  private static final int C = 390, N = 391, O = 392;

  private static byte[] bin(int d) {
    byte[] h = new byte[80];
    h[d] = 100;
    return h;
  }

  private static MolDistHistViz graph(int d, int... ids) {
    var v = new MolDistHistViz(ids.length);
    for (int id : ids) {
      var p = new PPNodeViz();
      p.add(id);
      v.addNode(p);
    }
    for (int i = 0; i < ids.length; i++)
      for (int j = i + 1; j < ids.length; j++) v.setDistHist(i, j, bin(d));
    v.realize();
    return v;
  }

  private static MolDistHist indexed(int... ids) {
    var g = graph(10, ids).getMolDistHist();
    int[][] atoms = new int[ids.length][1];
    for (int i = 0; i < ids.length; i++) atoms[i][0] = i;
    g.setNodeAtoms(atoms);
    return g;
  }

  private static SolutionCompleteGraph identity(int n, int... selected) {
    var s = new SolutionCompleteGraph();
    s.setNodesQuery(n);
    for (int i : selected) s.add((byte) i, (byte) i);
    return s;
  }

  private static ObjectiveBlurFlexophoreHardMatchUncovered objective(
      IMolDistHist query, IMolDistHist base) {
    var obj = new ObjectiveBlurFlexophoreHardMatchUncovered();
    obj.setBase(base);
    obj.setQuery(query);
    return obj;
  }

  @Test
  void settings() {
    var h =
        new DescriptorHandlerFlexophore(
            "ThreshNodeSimilarity=0.93, ThreshHistogramSimilarity=0.35, PPNodeMatchMode=1,"
                + " SingleConfQuery=true");
    assertTrue(h.isSingleConformationModeQuery());
    h.setModeQuery(true);
    h.setThreadMaster(() -> false);
    var copy = h.getThreadSafeCopy();
    assertNotSame(h, copy);
    assertNotSame(h.getObjectiveCompleteGraph(), copy.getObjectiveCompleteGraph());
    assertEquals(h.toStringParameter(), copy.toStringParameter());
    assertTrue(copy.getObjectiveCompleteGraph().isModeQuery());
    assertTrue(
        copy.getNewCompleteGraphMatcher().getObjectiveCompleteGraph()
            instanceof ObjectiveBlurFlexophoreHardMatchUncovered);
    assertTrue(copy.toStringParameter().contains("histogram similarity 0.35"));
    assertTrue(copy.toStringParameter().contains("threshold=0.93"));
    copy.setModeQuery(false);
    copy.setSingleConformationModeQuery(false);
    assertFalse(copy.isSingleConformationModeQuery());
    assertTrue(h.isSingleConformationModeQuery());
    assertTrue(h.getObjectiveCompleteGraph().isModeQuery());
    assertFalse(copy.getObjectiveCompleteGraph().isModeQuery());
    assertSame(DescriptorConstants.DESCRIPTOR_Flexophore, h.getInfo());
    assertEquals(h.getInfo().version, h.getVersion());
    assertSame(
        DescriptorHandlerFlexophore.getDefaultInstance(),
        DescriptorHandlerFlexophore.getDefaultInstance());
    assertThrows(RuntimeException.class, () -> h.setObjectiveQueryBiased(true));
  }

  @Test
  void failureAndEncoding() {
    var h = new DescriptorHandlerFlexophore();
    for (Object invalid : new Object[] {null, "", new MolDistHist(), new MolDistHistViz()}) {
      assertTrue(h.calculationFailed(invalid));
      assertEquals(DescriptorHandler.FAILED_STRING, h.encode(invalid));
    }
    assertNull(h.decode((String) null));
    assertNull(h.decode((byte[]) null));
    assertNull(h.decode(""));
    assertNull(h.decode(new byte[0]));
    assertSame(
        DescriptorHandlerFlexophore.FAILED_OBJECT, h.decode(DescriptorHandler.FAILED_STRING));
    assertSame(DescriptorHandlerFlexophore.FAILED_OBJECT, h.decode(DescriptorHandler.FAILED_BYTES));
    var g = indexed(C, N, O);
    String text = h.encode(g);
    for (var d : List.of(h.decode(text), h.decode(text.getBytes(StandardCharsets.UTF_8)))) {
      assertFalse(h.calculationFailed(d));
      assertEquals(g, d);
      assertArrayEquals(g.getNodeAtoms(), d.getNodeAtoms());
    }
    var v = graph(10, O, C, N);
    assertFalse(h.calculationFailed(v));
    assertEquals(v.getMolDistHist(), h.decode(h.encode(v)));
    for (var invalid : new Object[] {null, new MolDistHist(), new MolDistHistViz()}) {
      assertEquals(0, h.getSimilarity(g, invalid));
      assertEquals(0, h.getSimilarity(invalid, g));
    }
  }

  @Test
  void normalization() {
    assertEquals(0, DescriptorHandlerFlexophore.normalizeValue(-1));
    assertEquals(1, DescriptorHandlerFlexophore.normalizeValue(2));
    float previous = -1;
    for (int i = 0; i <= 32; i++) {
      // Inputs x = t^5 make the inner power x^(2/5) = t^2.
      double t = i / 32., r = 1 - t * t;
      float y = DescriptorHandlerFlexophore.normalizeValue(t * t * t * t * t);
      assertEquals(1 - r * r * Math.sqrt(r), y, 6e-8);
      assertTrue(y > previous);
      previous = y;
    }
  }

  @Test
  void overlap() {
    var q = graph(10, C, N, O);
    var b = q.copy();
    var o = objective(q, b);
    assertSame(q, o.getQuery());
    assertSame(b, o.getBase());
    assertFalse(o.isModeQuery());
    assertFalse(o.isModeFragment());
    assertFalse(o.isExcludeHistogramSimilarity());
    var all = identity(3, 2, 0, 1);
    for (int delta = 0; delta <= 8; delta++) {
      b = graph(10 + delta, O, N, C);
      o.setBase(b);
      // Overlap of two length-seven supports, divided by the smaller support.
      double f = Math.max(7 - delta, 0) / 7.;
      assertEquals(f >= .15, o.isValidSolution(all));
      assertEquals(f, o.getSimilarityHistogram(0, 1, 1, 0), 4e-8);
      assertEquals(f, o.getSimilarityHistograms(all), 4e-8);
      for (int i = 0; i < 3; i++) assertEquals(f, o.getSimilarityHistogramsForNode(all, i), 4e-8);
      assertEquals(1, o.getSimilarityNodes(all));
      assertEquals(f * f, o.getSimilarity(all), 1e-7);
      assertArrayEquals(bin(10 + delta), b.getDistHist(0, 1));
      assertArrayEquals(bin(10), q.getDistHist(0, 1));
    }
    assertTrue(o.toStringRecentSimilarityResults().contains("coverage query"));
    assertTrue(
        o.getDeltaNanoBaseBlur() >= 0
            && o.getDeltaNanoQueryBlur() >= 0
            && o.getDeltaNanoSimilarity() >= 0);
  }

  @Test
  void mappingAndWeights() {
    var q = graph(10, C, N, O);
    q.setNodeWeight(0, .5);
    q.setNodeWeight(1, 2);
    var b = graph(10, C, N, O);
    b.setDistHist(0, 1, bin(17));
    var o = objective(q, b);
    var s = identity(3, 2, 1, 0);
    assertFalse(o.isValidSolution(s));
    o.setExcludeHistogramSimilarity(true);
    assertTrue(o.isValidSolution(s));
    assertEquals(2. / 3, o.getSimilarityHistograms(s), 3e-8);
    assertEquals(1, o.getSimilarityHistogramsForNode(s, 0));
    assertEquals(.5, o.getSimilarityHistogramsForNode(s, 1));
    // The disjoint C–N edge loses weight 1. The other two carry 0.5 and 2.
    assertEquals(5. / 7, o.getSimilarity(s), 4e-8);
    o.setMatchingInfoInQueryAndBase(s);
    for (int i = 0; i < 3; i++) {
      assertEquals(2 - i, q.getInfo(i));
      assertEquals(2 - i, b.getInfo(i));
      assertEquals(1, q.getNode(i).getSimilarityMappingNodes());
    }
    assertFalse(o.areNodesMapping(0, 2));
    assertEquals(0, o.getSimilarityNodes(q.getNode(0), b.getNode(2)));
    assertEquals(1, o.getSimilarityNodes(q.getNode(2), b.getNode(2)));
    o.setVerbose(false);
  }

  @Test
  void mandatoryAndCoverage() {
    var q = graph(10, C, N, O);
    var b = q.copy();
    var o = objective(q, b);
    var pair = identity(3, 0, 1);
    assertTrue(o.isValidSolution(pair));
    // A two-point subset spans one of the two equal MST edges on both sides.
    assertEquals(1. / 36, o.getSimilarity(pair), 1e-9);
    assertEquals(4. / 9, o.getSimilarityNodes(pair), 2e-8);
    o.setModeQuery(true);
    assertEquals(0, o.getSimilarity(pair));
    assertEquals(0, o.getSimilarityNodes(pair));
    assertEquals(0, o.getSimilarityHistograms(pair));
    assertEquals(0, o.getSimilarityHistogramsForNode(pair, 0));
    o.setMarginQuery(1);
    assertEquals(4. / 9, o.getSimilarityNodes(pair), 2e-8);
    o.setModeQuery(false);
    q.addMandatoryPharmacophorePoint(2);
    o.setQuery(q);
    assertFalse(o.isValidSolution(pair));
    assertEquals(0, o.getSimilarity(pair));
    assertTrue(o.isValidSolution(identity(3, 0, 2)));
    assertEquals(1, o.getSimilarity(identity(3, 0, 1, 2)));
  }

  @Test
  void fragmentControls() {
    var v = graph(12, C, C);
    var o = objective(v, v.copy());
    assertFalse(o.isValidSolution(identity(2, 0, 1)));
    o.setFragmentNodesMapping(true);
    o.setBase(v);
    o.setQuery(v);
    assertTrue(o.isModeFragment());
    assertTrue(o.isValidSolution(identity(2, 0, 1)));
    assertEquals(1, o.getSimilarity(identity(2, 1)));
    assertEquals(1, o.getSimilarityNodes(identity(2, 1)));
    o.setBase(graph(13, C, C));
    assertFalse(o.isValidSolution(identity(2, 0, 1)));
  }

  @Test
  void operandReplacement() {
    var p = graph(10, C, N, O);
    var q = graph(17, N, N, O);
    var o = objective(p, p.copy());
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) o.areNodesMapping(i, j);
    assertEquals(1, o.getSimilarityHistogram(0, 1, 0, 1));
    assertEquals(3, o.toString().lines().count());
    o.setQuery(q);
    assertEquals(PIN ? 1 : 0, o.getSimilarityNodes(0, 0));
    assertEquals(PIN ? 1 : 0, o.getSimilarityHistogram(0, 1, 0, 1));
    assertFalse(o.areNodesMapping(0, 0));
    assertEquals(0, o.getSimilarityHistogram(0, 1, 0, 1));
    assertEquals(0, o.getSimilarityHistograms(identity(3, 0, 1, 2)));
    o.setBase(q);
    assertEquals(PIN ? 0 : 1, o.getSimilarityNodes(0, 0));
    assertEquals(PIN ? 0 : 1, o.getSimilarityHistogramsForNode(identity(3, 0, 1, 2), 0));
    assertTrue(o.isValidSolution(identity(3, 0, 1, 2)));
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) o.areNodesMapping(i, j);
    var smaller = graph(12, N, O);
    o.setBase(smaller);
    o.setQuery(smaller);
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) o.areNodesMapping(i, j);
    assertEquals(PIN ? 3 : 2, o.toString().lines().count());
  }

  @Test
  void optimisticReset() {
    var q = graph(10, N, O);
    var b = graph(16, N, O);
    var s = identity(2, 0, 1);
    for (double cutoff : new double[] {.15, .65}) {
      var o = new ObjectiveBlurFlexophoreHardMatchUncovered(-1, 1, .89, cutoff);
      o.setQuery(q);
      o.setBase(b);
      assertFalse(o.isValidSolution(s));
      o.setOptimisticHistogramSimilarity(true);
      o.setOptimisticHistogramSimilarity(true);
      assertTrue(o.isValidSolution(s));
      assertEquals(1, o.getSimilarity(s));
      o.setOptimisticHistogramSimilarity(false);
      assertEquals(PIN, o.isValidSolution(s));
      assertEquals(1. / 49, o.getSimilarity(s), 5e-9);
      o.setBase(graph(14, N, O));
      assertEquals(PIN || cutoff < 3. / 7, o.isValidSolution(s));
    }
  }

  private static MolDistHistViz uniform(int n) {
    int[] ids = new int[n];
    Arrays.fill(ids, O);
    return graph(10, ids);
  }

  @Test
  void sizeControls() {
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    var last = uniform(63);
    o.setBase(last);
    o.setQuery(last);
    assertTrue(o.areNodesMapping(62, 62));
    assertEquals(1, o.getSimilarityHistogram(61, 62, 62, 61));
    var tooLarge = uniform(65);
    assertThrows(RuntimeException.class, () -> o.setBase(tooLarge));
    assertThrows(RuntimeException.class, () -> o.setQuery(tooLarge));
  }

  @Test
  void maximumSize() {
    assertEquals(64, ConstantsFlexophore.MAX_NUM_NODES_FLEXOPHORE);
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    var m = uniform(64);
    if (PIN) {
      assertThrows(RuntimeException.class, () -> o.setBase(m));
      assertThrows(RuntimeException.class, () -> o.setQuery(m));
    } else {
      o.setBase(m);
      o.setQuery(m);
      assertTrue(o.areNodesMapping(63, 63));
      assertEquals(1, o.getSimilarityHistogram(62, 63, 63, 62));
      assertTrue(o.isValidSolution(identity(64, 62, 63)));
    }
  }

  @Test
  void invalidBase() {
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    var invalid = graph(10, 6);
    var e = assertThrows(RuntimeException.class, () -> o.setBase(invalid));
    assertTrue(e.getMessage().startsWith("Base"));
    o.setBase(graph(10, C));
    assertEquals(C, o.getBase().getNode(0).getInteractionType(0));
  }

  @Test
  void invalidQuery() {
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    o.setBase(graph(10, C));
    var e = assertThrows(RuntimeException.class, () -> o.setQuery(graph(10, 6)));
    assertTrue(e.getMessage().startsWith(PIN ? "Base" : "Query"));
    assertTrue(e.getMessage().contains("(6)"));
    o.setQuery(graph(10, C));
    assertTrue(o.areNodesMapping(0, 0));
  }

  @Test
  void handlerReuse() {
    var h = new DescriptorHandlerFlexophore();
    var q = indexed(C, N, O);
    var b = indexed(N, O);
    assertNull(h.getRecentSolution());
    assertEquals(1, h.getSimilarity(q, q));
    assertEquals(3, h.getRecentSolution().getSizeHeap());
    // Query MST length 2, matched edge length 1, complete base coverage.
    float expected = DescriptorHandlerFlexophore.normalizeValue(1f / 6);
    assertEquals(expected, h.getSimilarity(q, b));
    assertEquals(expected, h.getSimilarity(b, q));
    h.setModeQuery(true);
    assertEquals(0, h.getSimilarity(q, b));
    assertEquals(1, h.getSimilarity(b, q));
    h.setModeQuery(false);
    assertEquals(expected, h.getSimilarity(q, b));
    var result = h.getBestMatch(b, q);
    assertNotNull(result);
    assertEquals(3, result.getNodesQuery());
    assertEquals(2, result.getSizeHeap());
    assertEquals(-1, result.getSimilarityNode(0));
    for (int j = 1; j <= 2; j++) {
      assertEquals(j - 1, result.getIndexCorrespondingBaseNode(j));
      assertEquals(1, result.getSimilarityNode(j));
    }
    assertEquals(1. / 6, result.getSimilarity(), 1e-8);
    var v = graph(10, C, N, O);
    var w = graph(10, N, O);
    assertNotNull(h.getBestMatch(w, v));
    assertEquals(-1, v.getInfo(0));
    for (int j = 1; j <= 2; j++) assertEquals(v.getInfo(j), w.getInfo(j - 1));
    assertNull(h.getBestMatch(graph(40, N, O), v));
  }

  @Test
  void onePointSolution() {
    var h = new DescriptorHandlerFlexophore();
    var pair = indexed(N, O);
    var one = indexed(O);
    assertEquals(1, h.getSimilarity(pair, pair));
    var old = h.getRecentSolution();
    assertEquals(2, old.getSizeHeap());
    assertEquals(1, h.getSimilarity(one, one));
    assertEquals(PIN ? 0 : 1, h.getRecentSolution().getSizeHeap());
    assertEquals(2, old.getSizeHeap());
    var a = graph(10, O);
    var b = graph(10, O);
    for (var best :
        new ModelSolutionSimilarity[] {h.getBestMatch(one, one), h.getBestMatch(a, b)}) {
      if (PIN) assertNull(best);
      else {
        assertEquals(1, best.getSizeHeap());
        assertEquals(1, best.getNodesQuery());
        assertEquals(0, best.getIndexCorrespondingBaseNode(0));
        assertEquals(1, best.getSimilarityNode(0));
        assertEquals(1, best.getSimilarity());
      }
    }
    var matcher = h.getNewCompleteGraphMatcher();
    var objective = (ObjectiveBlurFlexophoreHardMatchUncovered) matcher.getObjectiveCompleteGraph();
    objective.setExcludeHistogramSimilarity(true);
    matcher.set(a, b);
    assertEquals(1, matcher.calculateNodeSimilarity());
    assertEquals(PIN ? 0 : 1, matcher.getSolutionsTop().size());
    assertEquals(PIN ? 0 : 1, matcher.getBestMatchingSolution().getSizeHeap());
    matcher.set(graph(10, C), b);
    assertEquals(0, matcher.calculateSimilarity());
    assertTrue(matcher.getSolutionsTop().isEmpty());
    assertEquals(0, matcher.getBestMatchingSolution().getSizeHeap());
    var colors = new FlexophoreAtomContributionColors(one, one, 1, 1);
    assertNull(colors.getMolRadius());
    assertNull(colors.getRefRadius());
  }

  @Test
  void completeColors() {
    var m = indexed(N, O);
    var q = indexed(N, O);
    var colors = new FlexophoreAtomContributionColors(m, q, 2, 2);
    assertSame(m, colors.getMolFlexophore());
    assertSame(q, colors.getRefFlexophore());
    assertArrayEquals(colors.getMolARGB(), colors.getRefARGB());
    assertArrayEquals(new float[] {1, 1}, colors.getMolRadius());
    assertArrayEquals(new float[] {1, 1}, colors.getRefRadius());
    for (int c : colors.getMolARGB()) assertEquals(255, c >>> 24);
    assertNotEquals(colors.getMolARGB()[0], colors.getMolARGB()[1]);
  }

  @Test
  void partialColors() {
    var m = indexed(N, O);
    var q = indexed(C, N, O);
    var colors = new FlexophoreAtomContributionColors(m, q, 2, 3);
    assertEquals(0, colors.getRefARGB()[0]);
    assertEquals(0, colors.getRefRadius()[0]);
    var radii = colors.getMolRadius();
    assertEquals(PIN ? 1 : 2, (radii[0] > 0 ? 1 : 0) + (radii[1] > 0 ? 1 : 0));
    for (int i = 0; i < 2; i++) {
      assertEquals(colors.getMolARGB()[i], colors.getRefARGB()[i + 1]);
      assertEquals(radii[i], colors.getRefRadius()[i + 1]);
      assertEquals(radii[i] > 0 ? 255 : 0, colors.getMolARGB()[i] >>> 24);
    }
  }

  private static StereoMolecule phenol(boolean water, boolean hydrogen) throws Exception {
    var m = new SmilesParser().parseMolecule((water ? "O." : "") + "Oc1ccccc1");
    if (hydrogen) m.addBond(water ? 1 : 0, m.addAtom(1), 1);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void suppliedConformation() throws Exception {
    var m = new SmilesParser().parseMolecule("OCCNCCO");
    for (int i = 0; i < 7; i++) {
      m.setAtomX(i, i * 1.4);
      m.setAtomY(i, .6 * (i % 2));
      m.setAtomZ(i, .2 * (i % 3));
    }
    var set = new ConformerSet();
    set.add(new Conformer(m));
    var h = new DescriptorHandlerFlexophore();
    var descriptor = h.createDescriptorSingleConf(m);
    assertEquals("[(391) (392) (392)]", descriptor.toStringNodes());
    assertEquals(descriptor, h.createDescriptorSingleConf(set));
    assertEquals(descriptor, h.createVisualDescriptorSingleConf(set).getMolDistHist());
    assertEquals(descriptor, h.createVisualDescriptor(set).getMolDistHist());
    assertEquals(1, h.getSimilarity(descriptor, descriptor));
    assertTrue(h.calculationFailed(h.createDescriptorSingleConf((ConformerSet) null)));
    assertTrue(h.calculationFailed(h.createVisualDescriptorSingleConf(null)));
    assertTrue(h.calculationFailed(h.createDescriptor(new SmilesParser().parseMolecule("CCO"))));
    assertTrue(
        h.calculationFailed(h.createDescriptor(new SmilesParser().parseMolecule("C".repeat(71)))));
  }

  private static class Controlled extends DescriptorHandlerFlexophore {
    final Exception cause = new Exception("synthetic conformer failure");
    boolean fail = true;

    Controlled() {
      creatorMolDistHistViz =
          new CreatorMolDistHistViz() {
            @Override
            public MolDistHistViz create(StereoMolecule m) throws Exception {
              if (fail) throw cause;
              return createFromGivenConformation(m);
            }
          };
    }
  }

  @Test
  void creationFailure() throws Exception {
    var h = new Controlled();
    assertNull(h.createVisualDescriptor(phenol(false, false)));
    assertSame(PIN ? null : h.cause, h.getRecentException());
    assertSame(DescriptorHandlerFlexophore.FAILED_OBJECT, h.createDescriptor(phenol(false, false)));
    assertSame(PIN ? null : h.cause, h.getRecentException());
    h.fail = false;
    assertFalse(h.calculationFailed(h.createDescriptor(phenol(false, false))));
    assertNull(h.getRecentException());
    h.fail = true;
    assertNull(h.createVisualDescriptor(phenol(false, false)));
    assertTrue(h.calculationFailed(h.createDescriptor(new StereoMolecule())));
    assertNull(h.getRecentException());
  }

  private static void phenolAtoms(MolDistHist result, int start) {
    assertEquals(2, result.getNumPPNodes());
    var atoms = result.getNodeAtoms();
    assertEquals(2, atoms.length);
    assertArrayEquals(new int[] {start}, atoms[0]);
    var ring = atoms[1].clone();
    Arrays.sort(ring);
    assertArrayEquals(java.util.stream.IntStream.range(start, start + 7).toArray(), ring);
  }

  @Test
  void mappedPhenol() throws Exception {
    var h = new DescriptorHandlerFlexophore();
    h.setIncludeNodeAtoms(true);
    for (boolean water : new boolean[] {false, true})
      phenolAtoms(h.createDescriptor(phenol(water, false)), water ? 1 : 0);
    phenolAtoms(h.createDescriptor(phenol(false, true)), 0);
    h.setIncludeNodeAtoms(false);
    assertNull(h.createDescriptor(phenol(true, true)).getNodeAtoms());
  }

  @Test
  void retainedHydrogen() throws Exception {
    var h = new DescriptorHandlerFlexophore();
    h.setIncludeNodeAtoms(true);
    var m = phenol(true, true);
    assertEquals(9, m.getAllAtoms());
    assertEquals(8, m.getAtoms());
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.createDescriptor(m));
    else phenolAtoms(h.createDescriptor(m), 1);
  }

  @Test
  void rawPositiveBin() {
    var a = graph(1, N, O);
    var b = a.copy();
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    o.setSlidingWindowDistHistNull();
    o.setBase(b);
    o.setQuery(a);
    var both = identity(2, 0, 1);
    assertTrue(o.isValidSolution(both));
    assertEquals(1, o.getSimilarity(both));
    o.setBase(graph(2, N, O));
    assertFalse(o.isValidSolution(both));
    assertEquals(0, o.getSimilarity(both));
    // Default smoothing moves some of bin zero into the nonzero support.
    var origin = graph(0, N, O);
    assertEquals(1, objective(origin, origin).getSimilarity(both));
  }

  @Test
  void zeroExtent() {
    var s = identity(2, 0, 1);
    var origin = graph(0, N, O);
    for (boolean fragment : new boolean[] {false, true}) {
      var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
      if (fragment) o.setFragmentNodesMapping(true);
      else o.setSlidingWindowDistHistNull();
      o.setQuery(origin);
      o.setBase(origin.copy());
      assertTrue(o.isValidSolution(s));
      assertEquals(1, o.getSimilarityNodes(s));
      assertEquals(1, o.getSimilarityHistograms(s));
      assertEquals(PIN ? Float.NaN : 1f, o.getSimilarity(s));
      o.setBase(graph(3, N, O));
      assertFalse(o.isValidSolution(s));
      assertEquals(PIN ? Float.NaN : 0f, o.getSimilarity(s));
      o.setQuery(graph(3, N, O));
      o.setBase(origin);
      assertFalse(o.isValidSolution(s));
      assertEquals(PIN ? Float.NaN : 0f, o.getSimilarity(s));
    }
  }

  @Test
  void extensionCounts() {
    var scorer = new ObjectiveBlurFlexophoreHardMatchUncovered();
    var matcher = new CompleteGraphMatcher<IMolDistHist>(scorer);
    matcher.setVerbose(false);
    matcher.setMaxNumSolutions(1000);
    var pair = graph(10, C, O);
    matcher.set(pair, pair.copy());
    assertEquals(0, matcher.getCreatedSolutions());
    assertEquals(0, matcher.getValidSolutions());
    assertEquals(1, matcher.calculateSimilarity());
    // Two matching starts give the same complete assignment in opposite orders.
    assertEquals(2, matcher.getCreatedSolutions());
    assertEquals(1, matcher.getValidSolutions());
    assertEquals(1, matcher.getSolutionsTop().size());
    matcher.set(graph(40, C, O), pair);
    assertEquals(0, matcher.calculateSimilarity());
    assertEquals(4, matcher.getCreatedSolutions());
    assertEquals(1, matcher.getValidSolutions());
    assertTrue(matcher.getSolutionsTop().isEmpty());
    assertEquals(0, matcher.getBestMatchingSolution().getSizeHeap());
    var nodes = new ObjectiveBlurFlexophoreHardMatchUncovered();
    matcher.setObjective(nodes);
    assertSame(nodes, matcher.getObjectiveCompleteGraph());
    matcher.set(graph(40, C, O), pair);
    assertThrows(RuntimeException.class, matcher::calculateNodeSimilarity);
    nodes.setExcludeHistogramSimilarity(true);
    for (boolean option : new boolean[] {true, false}) {
      matcher.setNodeSimilarityWithoutSizeDifference(option);
      assertEquals(1, matcher.calculateNodeSimilarity());
      assertEquals(2, matcher.getBestMatchingSolution().getSizeHeap());
    }
  }
}
