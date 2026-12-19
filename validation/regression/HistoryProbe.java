import static com.actelion.research.chem.Molecule.*;
import com.actelion.research.chem.*;
public class HistoryProbe {
 static StereoMolecule init(boolean cc) {
   StereoMolecule m=new StereoMolecule();
   if(cc) {
     m.addAtom(6); m.addAtom(6);
     m.addBond(0,1,cBondTypeSingle);
     m.setAtomX(1,1.5);
   } else m.addAtom(16);
   return m;
 }
 static void edit(StereoMolecule m, boolean cc) {
   if (cc) m.addBond(0,1,cBondTypeDouble);
   else m.setAtomAbnormalValence(0,4);
 }
 public static void main(String[] argv) {
   for (boolean cc:new boolean[]{true,false}) {
     StereoMolecule m=init(cc);
     StereoMolecule expected=init(cc);
     edit(expected,cc);
     String original=m.getIDCode();
     int helper=m.getHelperArrayStatus();
     edit(m,cc);
     assert helper==m.getHelperArrayStatus();
     m.ensureHelperArrays(cHelperCIP);
     System.out.println("before="+original+" after="+m.getIDCode()+" helpers="+helper+
       " raw="+(cc?m.getBondOrder(0):m.getAtomAbnormalValence(0))+
       " conn="+(cc?m.getConnBondOrder(0,0):"-")+" H="+m.getImplicitHydrogens());
     assert m.getIDCode().equals(original);
     assert !expected.getIDCode().equals(original);
     m.invalidateHelperArrays(cHelperCIP);
     m.ensureHelperArrays(cHelperCIP);
     assert m.getIDCode().equals(expected.getIDCode());
     assert m.getImplicitHydrogens()==4;
     System.out.println("after invalidation="+m.getIDCode()+" H="+m.getImplicitHydrogens());
   }
 }
}
