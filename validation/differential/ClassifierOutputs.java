import com.actelion.research.chem.reaction.*;
import com.google.gson.Gson;
import java.util.*;
public class ClassifierOutputs {
  static final Gson gson = new Gson();
  static ReactionClassifier c = new ReactionClassifier();

  static void observe(String label, boolean reverse, int mode, DatabaseReaction r) {
    r.setReactionRegNo(0x123456);
    r.setReactionYield(91);
    for(int rep=0;rep<2;rep++) {
      int status=c.classify(mode,r);
      var result=c.getClassificationResult();
      var graph=new ArrayList<Integer>();
      for (int i=0;i<r.getMolecules();i++) {
        var m=r.getMolecule(i);
        graph.add(m.getAllAtoms());
        for (int a=0;a<m.getAllAtoms();a++) {
          graph.add(m.getAtomicNo(a));graph.add(m.getAtomMapNo(a));
          graph.add(m.isMarkedAtom(a)?1:0);
        }
        graph.add(m.getAllBonds());
        for (int b=0;b<m.getAllBonds();b++){
          graph.add(m.getBondAtom(0,b));graph.add(m.getBondAtom(1,b));graph.add(m.getBondType(b));
        }
      }
      System.out.println(gson.toJson(new Object[]{label, reverse, mode, rep, status,graph,result}));
    }
  }

  public static void main(String[] args) throws Exception {
    ClassifierCarbonTest.guard(args);
    var specimens=new LinkedHashMap<String,String[]>();
    specimens.put("halide",new String[]{"[CH3:1][CH3:2]","[CH3:1]Br","[CH3:2]Br"});
    specimens.put("ethyl",new String[]{"[CH3:1][CH2:2][CH3:3]","[CH3:1]Br","Br[CH2:2][CH3:3]"});
    specimens.put("two", new String[]{"[CH2:1]1[CH2:2][CH2:3][CH2:4]1","[CH2:1]=[CH2:2]","[CH2:3]=[CH2:4]"});
    specimens.put("DA", new String[]{"[CH2:1]1[CH:2]=[CH:3][CH2:4][CH2:5][CH2:6]1","[CH2:1]=[CH:2][CH:3]=[CH2:4]","[CH2:5]=[CH2:6]"});
    specimens.put("mixed",new String[]{"[CH3:1][CH2:2][CH2:3][CH3:4]","[CH3:1]Br","[CH2:2]=[CH2:3]","[CH3:4]Br"});
    specimens.put("cope",new String[]{"[CH2:3]=[CH:2][CH2:1][CH2:6][CH:5]=[CH2:4]","[CH2:1]=[CH:2][CH2:3][CH2:4][CH:5]=[CH2:6]"});
    specimens.put("sub",new String[]{"[CH3:1]O","[CH3:1]Br"});
    specimens.put("oxo",new String[]{"[CH2:1]=[O:2]","[CH3:1][OH:2]"});
    specimens.put("hydr",new String[]{"[CH3:1][CH3:2]","[CH2:1]=[CH2:2]"});
    specimens.put("same",new String[]{"[CH4:1]","[CH4:1]"});
    for (int mode:ClassifierCarbonTest.MODES) {
      for (boolean rev:new boolean[]{false,true}) {
        for(var entry:specimens.entrySet()) {
          String[] s=entry.getValue();
          observe(entry.getKey(),rev,mode,ClassifierCarbonTest.pair(rev,s[0],Arrays.copyOfRange(s,1,s.length)));
        }
      }
      for (int mask=0;mask<64;mask++)
        observe("electro"+mask,(mask&2)!=0,mode,ClassifierCarbonTest.electrocyclic(mask));
    }
  }
}
