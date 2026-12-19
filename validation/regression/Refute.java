import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import static com.actelion.research.chem.SSSearcher.*;
class Refute {
  static void require(boolean b){if(!b) throw new AssertionError();}
  static StereoMolecule nitrogen(boolean fragment, int level){
    var m=new StereoMolecule();m.addAtom(7);m.setFragment(fragment);
    m.ensureHelperArrays(level);
    return m;
  }
  public static void main(String[] args)throws Exception{
    int searches=0,maps=0;
    for(int level:new int[]{Molecule.cHelperNeighbours,Molecule.cHelperRings,Molecule.cHelperCIP,Molecule.cHelperAll}){
      for(int flag:new int[]{cMatchAtomMass,cMatchAtomCharge}) for(boolean strict:new boolean[]{true,false}){
        var q=nitrogen(true,level);var t=nitrogen(false,level);
        if(flag==cMatchAtomMass)t.setAtomMass(0,15);else t.setAtomCharge(0,1);
        t.ensureHelperArrays(level);
        int first=strict?flag:0,second=strict?0:flag;
        var s=new SSSearcher(first);s.setMol(q,t);
        int n=s.findFragmentInMolecule(cCountModeRigorous,first);
        require(n==(strict?0:1));
        q.ensureHelperArrays(level);t.ensureHelperArrays(level);
        s.setupAtomAndBondFeatures(second);
        require(s.findFragmentInMolecule(cCountModeRigorous,second)==n);
        s.setMol(q,t);
        require(s.findFragmentInMolecule(cCountModeRigorous,second)==1-n);
        searches++;
      }
      for(boolean fragment:new boolean[]{false,true}) for(boolean auto:new boolean[]{false,true}) {
        var r=new Reaction();
        var a=nitrogen(fragment,level);var b=nitrogen(fragment,level);
        a.setAtomMapNo(0,1,auto);b.setAtomMapNo(0,1,auto);
        r.addReactant(a);r.addProduct(b);
        require(a.getAtoms()==1&&b.getAtoms()==1);
        require(a.getAtomMapNo(0)==1&&b.getAtomMapNo(0)==1);
        require(!r.isPerfectlyMapped());
        r.validateMapping();
        require(r.isMapped()&&r.getHighestMapNo()==1&&!r.isPerfectlyMapped());
        maps++;
      }
    }
    System.out.println(searches+" stale mode switches, "+maps+" bijections rejected");
  }
}
