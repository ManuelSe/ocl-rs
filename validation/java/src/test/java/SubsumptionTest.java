import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SubsumptionTest {
  private static final boolean PIN = true;

  private static StereoMolecule carbon(int n, boolean closed, boolean fragment, int level) {
    StereoMolecule m = new StereoMolecule();
    for (int i=0; i<n; i++) {
      m.addAtom(6);
      if (i>0) m.addBond(i-1,i,1);
    }
    if (closed) m.addBond(n-1,0,1);
    m.setFragment(fragment);
    if (level!=0) m.ensureHelperArrays(level);
    return m;
  }

  private static void check(StereoMolecule small, StereoMolecule large, boolean retain) {
    boolean sf = small.isFragment(), lf = large.isFragment();
    for (boolean reverse:new boolean[]{false,true}) {
      var pair = reverse ? List.of(large,small) : List.of(small,large);
      var actual = ExtendedMoleculeFunctions.removeSubStructures(pair);
      var expected = retain ? pair : List.of(large);
      assertEquals(expected.size(),actual.size());
      for (int i=0; i<actual.size(); i++) assertSame(expected.get(i),actual.get(i));
      assertEquals(sf,small.isFragment());
      assertEquals(lf,large.isFragment());
    }
  }

  @Test
  void chains() {
    for (int i=2; i<=7; i++)
      for (boolean fragment:new boolean[]{false,true})
        for (int level:new int[]{0,Molecule.cHelperNeighbours,Molecule.cHelperRings,
            Molecule.cHelperParities,Molecule.cHelperCIP}) {
          var a = carbon(i,false,fragment,level);
          var b = carbon(i+1,false,fragment,level);
          check(a,b,PIN && (!fragment || level==0));
          check(carbon(i+1,false,fragment,level),carbon(i+1,true,fragment,level),PIN);
          var query = new StereoMolecule(a);
          query.setFragment(true);
          MoleculeFilter filter = new SubstructureFilter(query);
          assertTrue(filter.moleculeQualifies(b));
        }
  }

  @Test
  void distinctAndDuplicate() {
    assertTrue(ExtendedMoleculeFunctions.removeSubStructures(List.of()).isEmpty());
    var c = carbon(3,false,true,Molecule.cHelperCIP);
    var cc = carbon(4,false,true,Molecule.cHelperCIP);
    check(c,cc,false);
    check(cc,cc,true);
    check(c,carbon(3,false,true,Molecule.cHelperCIP),true);
    var n = new SmilesParser().parseMolecule("N");
    check(n,cc,true);
    var unsaturated = new SmilesParser().parseMolecule("C=C");
    unsaturated.setFragment(true);
    unsaturated.ensureHelperArrays(Molecule.cHelperNeighbours);
    check(unsaturated,cc,true);
    var input = List.of(cc,n,c,unsaturated,cc);
    var out = ExtendedMoleculeFunctions.removeSubStructures(input);
    assertEquals(List.of(cc,n,unsaturated,cc),out);
    assertEquals(5,input.size());
  }

  @Test
  void filteredBias() {
    var q = new SmilesParser().parseMolecule("N");
    q.setFragment(true);
    MoleculeFilter f = new SubstructureFilter(q);
    class NitrogenBias implements MutationBiasProvider {
      int initial;
      int calls;
      public void setBiasReference(StereoMolecule m) {initial=m.getAllAtoms();}
      public double getBiasFactor(StereoMolecule m) {
        calls++;
        assertEquals(initial+1,m.getAllAtoms());
        return f.moleculeQualifies(m) ? 4 : 1;
      }
    }
    var counter = new NitrogenBias();
    MutationBiasProvider bias = counter;
    var source = new SmilesParser().parseMolecule("CO");
    bias.setBiasReference(source);
    assertEquals(4,bias.getBiasFactor(new SmilesParser().parseMolecule("CNO")));
    assertEquals(1,bias.getBiasFactor(new SmilesParser().parseMolecule("CCO")));
    Mutator mutator = new Mutator((String)null);
    mutator.setBiasProvider(bias);
    var choices = mutator.generateMutationList(source,Mutation.MUTATION_INSERT_ATOM,false);
    assertEquals(5,choices.size());
    assertEquals(7,counter.calls);
    assertEquals(1,choices.stream().filter(c -> c.mProbability==4).count());
    assertEquals(4,choices.stream().filter(c -> c.mProbability==1).count());
  }
}
