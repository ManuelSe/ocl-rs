import com.actelion.research.chem.*;
import static com.actelion.research.chem.SmilesParser.*;

public class AtomListCensus {
  static StereoMolecule parse(SmilesParser p, String text) throws Exception {
    StereoMolecule m = new StereoMolecule();
    p.parse(m,text);
    return m;
  }
  public static void main(String[] args) throws Exception {
    String[] symbols = {"B","C","N","O","F","P","S","Cl","Br","I"};
    String[] targets = {"CN","CCN","NCN","CN(C)C","CNC","NC(C)C","NN","NF","ON","ClN","BrN","IN","PN","SN","OC","C#N"};
    int total=0, disagreement=0, missed=0, falsePositive=0, falseNegative=0;
    var guess = new SmilesParser(SMARTS_MODE_GUESS);
    var fixed = new SmilesParser(SMARTS_MODE_IS_SMARTS);
    var ss = new SSSearcher();
    var ms = new StereoMolecule[targets.length];
    for (int i=0;i<ms.length;i++) ms[i]=parse(new SmilesParser(),targets[i]);
    for (String a : symbols) for (String b : symbols) if (!a.equals(b)) {
      String list = "["+a+","+b+"]";
      for (String q : new String[]{list+"[NH2]", "[NH2]"+list}) {
        var x=parse(guess,q);
        var y=parse(fixed,q);
        if (!guess.isSmarts()) missed++;
        if (!x.getIDCode().equals(y.getIDCode())) disagreement++;
        for (var m : ms) {
          ss.setMol(x,m);
          boolean match=ss.isFragmentInMolecule();
          ss.setMol(y,m);
          boolean reference=ss.isFragmentInMolecule();
          if (match && !reference) falsePositive++;
          if (!match && reference) falseNegative++;
          total++;
        }
      }
    }
    System.out.println("undetected="+missed+" identities="+disagreement+" comparisons="+total
        +" guessOnly="+falsePositive+" explicitOnly="+falseNegative);
  }
}
