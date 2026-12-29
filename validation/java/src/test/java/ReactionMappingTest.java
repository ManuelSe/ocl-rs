import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import com.actelion.research.chem.reaction.mapping.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionMappingTest {
  private static final boolean PIN = true;

  private static StereoMolecule m(String smiles) {
    var mol=new SmilesParser().parseMolecule(smiles);
    assertNotNull(mol);
    mol.ensureHelperArrays(Molecule.cHelperCIP);
    return mol;
  }

  private static Reaction reaction(String a,String b) {
    Reaction r=new Reaction();
    r.addReactant(m(a));
    r.addProduct(m(b));
    return r;
  }

  private static int[] labels(StereoMolecule m) {
    int[] result=new int[m.getAtoms()];
    Arrays.setAll(result,m::getAtomMapNo);
    return result;
  }

  private static void paired(int[] x,int[] y) {
    Set<Integer> a=new HashSet<>(),b=new HashSet<>();
    for (int i:x) if (i!=0) assertTrue(i>0 && a.add(i));
    for (int i:y) if (i!=0) assertTrue(i>0 && b.add(i));
    assertEquals(a,b);
  }

  @Test void oxidation() {
    var a=m("CCO");
    var b=m("CC=O");
    int[] x=new int[3], y=new int[3];
    var g=new SimilarityGraphBasedReactionMapper();
    assertTrue(g.map(a,b,x,y,null));
    assertArrayEquals(x,y);
    assertTrue(Arrays.stream(x).allMatch(i->i>0));
    paired(x,y);
    assertEquals(-1f,g.getScore());
    assertEquals(1,g.getGraphMapNoCount());
    var score=new MappingScorer(a,b);
    assertArrayEquals(new int[]{0,1,2},score.createReactantToProductAtomMap(x,y));
    assertEquals(-1f,score.scoreMapping(new int[]{0,1,2}));
    assertTrue(SimilarityGraphBasedReactionMapper.hasOxo(b,1));
    assertFalse(SimilarityGraphBasedReactionMapper.hasOxo(b,1,2));
    assertTrue(SimilarityGraphBasedReactionMapper.hasNonCarbonNeighbour(a,1));
    assertFalse(SimilarityGraphBasedReactionMapper.hasNonCarbonNeighbour(a,1,2));
  }

  @Test void forbiddenPair() {
    for (String name:List.of("CO","CN","CCO","CCN")) {
      for (int i=0;i<m(name).getAtoms();i++) {
        var a=m(name);
        var b=m(name);
        int[] x=new int[a.getAtoms()],y=new int[b.getAtoms()];
        boolean[][] veto=new boolean[x.length][];
        veto[i]=new boolean[y.length];
        veto[i][i]=true;
        var g=new SimilarityGraphBasedReactionMapper();
        assertTrue(g.map(a,b,x,y,veto));
        paired(x,y);
        assertEquals(PIN,x[i]!=0 && x[i]==y[i]);
        assertTrue(Arrays.stream(x).anyMatch(k->k>0));
      }
    }
  }

  @Test void isotope() {
    for (String[] names:new String[][]{{"CO","[13CH3]O"},{"CO","C[18OH]"},{"CN","C[15NH2]"}}) {
      for (int k=0;k<2;k++) {
        var a=m(names[k]);
        var b=m(names[1-k]);
        int[] x=new int[2], y=new int[2];
        var g=new SimilarityGraphBasedReactionMapper();
        assertTrue(g.map(a,b,x,y,null));
        paired(x,y);
        for (int i=0;i<2;i++) {
          assertEquals(PIN || a.getAtomMass(i)==b.getAtomMass(i),x[i]!=0);
          assertEquals(x[i],y[i]);
        }
      }
    }
  }

  @Test void isotopeControl() {
    var a=m("[13CH3]O");
    var b=m("O[13CH3]");
    int[] x=new int[2], y=new int[2];
    var g=new SimilarityGraphBasedReactionMapper();
    assertTrue(g.map(a,b,x,y,null));
    assertTrue(x[0]>0 && x[1]>0);
    assertArrayEquals(new int[]{x[1],x[0]},y);
    var c=new ReactionCenterMapper(a,m("CO"),new int[2],new int[2],0,null);
    assertEquals(1,c.getMappedAtomCount());
    assertEquals(-3.8f,c.completeAndScoreMapping());
  }

  @Test void winningSequence() {
    String left="C(CO)C(O)CO",right="OCC(O)C";
    var r=reaction(left,right);
    var g=new SimilarityGraphBasedReactionMapper();
    assertTrue(g.map(r));
    assertEquals(2,g.getAtomPairSequenceCount());
    assertEquals(-2f,g.getScore());
    var a=r.getReactant(0);
    var b=r.getProduct(0);
    int[] x=labels(a),y=labels(b);
    paired(x,y);
    var scorer=new MappingScorer(a,b);
    int[] actual=scorer.createReactantToProductAtomMap(x,y);
    assertEquals(PIN ? -5.8f : -2f,scorer.scoreMapping(actual));
    int[] u=new int[7],v=new int[5];
    assertTrue(g.map(m(left),m(right),u,v,null));
    int[] direct=scorer.createReactantToProductAtomMap(u,v);
    assertEquals(-2f,scorer.scoreMapping(direct));
    assertEquals(!PIN,Arrays.equals(actual,direct));
    // A single C-C cut costs 2 and preserves the five product atoms.
    assertArrayEquals(new int[]{4,-1,-1,2,3,1,0},direct);
  }

  @Test void centerCounts() {
    for (String name:List.of("CC","CCO","CCCO")) {
      var a=m(name);
      int[] x=new int[a.getAtoms()],y=x.clone();
      var c=new ReactionCenterMapper(a,m(name),x,y,0,null);
      int singleton=name.endsWith("O") ? 1 : 0;
      assertEquals(singleton,c.getMappedAtomCount());
      for (int i=0;i<2;i++) {
        assertEquals(0.0,c.completeAndScoreMapping(),0.0);
        paired(x,y);
        assertEquals(x.length,Arrays.stream(x).filter(k->k!=0).count());
        assertEquals(PIN ? singleton : x.length,c.getMappedAtomCount());
        assertTrue(Arrays.stream(x).allMatch(k->k<=x.length));
      }
    }
  }

  @Test void components() throws Exception {
    Reaction r=reaction("CC","OCC");
    r.addReactant(m("O"));
    var g=new SimilarityGraphBasedReactionMapper();
    g.mergeReactantsAndProducts(r);
    assertEquals(3,g.getReactant().getAtoms());
    assertEquals(3,g.getProduct().getAtoms());
    g.copyMapNosToReaction(r,new int[]{2,3,1},new int[]{1,3,2},3);
    assertArrayEquals(new int[]{2,3},labels(r.getReactant(0)));
    assertArrayEquals(new int[]{1},labels(r.getReactant(1)));
    assertArrayEquals(new int[]{1,3,2},labels(r.getProduct(0)));
    r.validateMapping();
    var a=m("CC");
    var b=m("C.C");
    assertEquals(-2f,new MappingScorer(a,b).scoreMapping(new int[]{0,1}));
    assertEquals(-2f,new MappingScorer(b,a).scoreMapping(new int[]{0,1}));
  }

  @Test void manualAnchors() throws Exception {
    var r=reaction("CCO","OCC");
    var a=r.getReactant(0);
    var b=r.getProduct(0);
    a.setAtomMapNo(0,7,false);
    b.setAtomMapNo(2,7,false);
    var g=new SimilarityGraphBasedReactionMapper();
    assertTrue(g.map(r));
    assertEquals(1,a.getAtomMapNo(0));
    assertEquals(a.getAtomMapNo(0),b.getAtomMapNo(2));
    assertFalse(a.isAutoMappedAtom(0));
    assertFalse(b.isAutoMappedAtom(2));
    assertTrue(a.isAutoMappedAtom(1));
    r.validateMapping();
  }

  @Test void sparseLabels() throws Exception {
    var r=reaction("CO","OC");
    var a=r.getReactant(0);
    var b=r.getProduct(0);
    for (int i=0;i<2;i++) {
      a.setAtomMapNo(i,7+10*i,false);
      b.setAtomMapNo(1-i,7+10*i,false);
    }
    r.validateMapping();
    var s=new MappingScorer(a,b);
    assertArrayEquals(new int[]{1,2},labels(a));
    assertArrayEquals(new int[]{2,1},labels(b));
    assertArrayEquals(new int[]{1,0},s.createReactantToProductAtomMap(labels(a),labels(b)));
    assertArrayEquals(new int[]{-1,0},s.createReactantToProductAtomMap(
        new int[]{0,1},new int[]{1,0}));
  }

  @Test void cancellation() {
    var g=new SimilarityGraphBasedReactionMapper();
    g.setThreadMaster(()->true);
    var r=reaction("CO","OC");
    assertFalse(g.map(r));
    assertArrayEquals(new int[2],labels(r.getReactant(0)));
    var enhanced=new ChemicalRuleEnhancedReactionMapper();
    enhanced.setThreadMaster(()->true);
    assertFalse(enhanced.map(r));
    enhanced.setThreadMaster(()->false);
    enhanced.setMaximumRuleTries(0);
    assertSame(r,enhanced.mapReaction(r,new SSSearcher()));
    assertEquals(0,enhanced.getScore(),0.0);
    assertNull(enhanced.getAppliedRule());
    assertTrue(enhanced.getHistory().startsWith("no rule:"));
  }

  private static ChemicalRule rule(String product,int mode) {
    var r=reaction("CO",product);
    for (var side:List.of(r.getReactant(0),r.getProduct(0))) {
      side.setFragment(true);
      side.setAtomMapNo(0,1,false);
      if (product.equals("C=O")) side.setAtomMapNo(1,2,false);
    }
    return new ChemicalRule("test",ReactionEncoder.encode(r,false,mode));
  }

  @Test void ruleControl() {
    var rule=rule("C=O",ReactionEncoder.INCLUDE_DEFAULT);
    assertEquals("test_S",rule.getName());
    assertEquals(0.25f,rule.getPanalty());
    assertEquals(2,rule.getReactantAtomSymmetryConstraints().length);
    assertEquals(2,rule.getProduct().getAllAtoms());
    var a=m("CO");
    int[] match=rule.getReactant().getAtomicNo(0)==6 ? new int[]{0,1} : new int[]{1,0};
    assertNull(rule.apply(a,match));
    assertEquals(2,a.getBondOrder(0));
    assertNull(rule.createVetoMatrix(2,match,2,match));
    var substitution=rule("CN",ReactionEncoder.INCLUDE_DEFAULT);
    assertEquals(0.95f,substitution.getPanalty());
    assertEquals("test_U",substitution.getName());
  }

  @Test void ruleWithoutCoordinates() {
    if (PIN) assertThrows(NullPointerException.class,()->rule("C=O",ReactionEncoder.INCLUDE_MAPPING));
    else assertEquals(0.25f,rule("C=O",ReactionEncoder.INCLUDE_MAPPING).getPanalty());
  }

  @Test void oneRule() {
    for (int limit:new int[]{0,1,20}) {
      var g=new ChemicalRuleEnhancedReactionMapper();
      g.setMaximumRuleTries(limit);
      var r=reaction("CCC1OCOC1","OC1COCCC1");
      assertTrue(g.map(r));
      boolean applied=limit==20 || (!PIN && limit==1);
      assertEquals(applied,g.getAppliedRule()!=null);
      assertEquals(applied ? -0.9625f : -3.85f,g.getScore());
      if (applied) assertEquals("s_S",g.getAppliedRule().getName());
    }
  }

  // Two- and three-carbon paths. Each changed C-C edge costs 2.
  private static int sharedEdges(int[] a, int[] b) {
    int shared = 0;
    for (int i = 1; i < a.length; i++)
      for (int j = 1; j < b.length; j++)
        if (a[i] > 0
            && a[i - 1] > 0
            && ((a[i] == b[j] && a[i - 1] == b[j - 1]) || (a[i] == b[j - 1] && a[i - 1] == b[j])))
          shared++;
    return shared;
  }

  private static boolean allowed(int mask, int[] a, int[] b) {
    for (int i = 0; i < a.length; i++)
      for (int j = 0; j < b.length; j++)
        if (a[i] != 0 && a[i] == b[j] && (mask & (1 << (i * b.length + j))) != 0) return false;
    return true;
  }

  // Enumerate every injective assignment by permuting labels on the larger side.
  private static int bestOverlap(int mask, int n, int m) {
    int best = -1;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) {
        if (i == j || Math.max(n, m) == 2 && (i == 2 || j == 2)) continue;
        int[] x = new int[Math.min(n, m)];
        int[] y = new int[Math.max(n, m)];
        x[0] = y[i] = 1;
        x[1] = y[j] = 2;
        if (x.length == 3) x[2] = y[3 - i - j] = 3;
        if (n <= m ? allowed(mask, x, y) : allowed(mask, y, x))
          best = Math.max(best, sharedEdges(x, y));
      }
    return best;
  }

  @Test
  void forbiddenCenterPairs() {
    for (int n : new int[] {2, 3})
      for (int p : new int[] {2, 3}) {
        // Unequal sizes characterize the fallback outside the stoichiometric premise.
        var a = m("C".repeat(n));
        var b = m("C".repeat(p));
        for (int mask = 0; mask < (1 << (n * p)); mask++) {
          boolean[][] veto = new boolean[n][];
          for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
              if ((mask & (1 << (i * p + j))) != 0) {
                if (veto[i] == null) veto[i] = new boolean[p];
                veto[i][j] = true;
              }
          int[] x = new int[n], y = new int[p];
          int best = bestOverlap(mask, n, p);
          float score = new ReactionCenterMapper(a, b, x, y, 0, veto).completeAndScoreMapping();
          assertTrue(allowed(mask, x, y));
          if (best == -1) {
            assertEquals(-1e10f, score);
            assertArrayEquals(new int[n], x);
            assertArrayEquals(new int[p], y);
          } else {
            assertEquals(-2f * (n + p - 2 - 2 * best), score, 0f);
            assertEquals(best, sharedEdges(x, y));
            for (int[] ids : List.of(x, y)) {
              Arrays.sort(ids);
              for (int k = 0; k < ids.length; k++)
                assertEquals(Math.max(0, k + 1 - ids.length + Math.min(n, p)), ids[k]);
            }
          }
        }
      }
  }
}
