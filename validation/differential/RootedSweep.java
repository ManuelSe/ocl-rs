import com.actelion.research.chem.*;

public class RootedSweep {
  public static void main(String[] args) {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    var decoder = new IDCodeParser();
    for (int n = 3; n <= 12; n++) {
      for (int w = 0; w < (1 << n); w++) {
        var m = RootedRingTest.build(n, w);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        String id = m.getIDCode();
        var back = decoder.getCompactMolecule(id);
        back.ensureHelperArrays(Molecule.cHelperCIP);
        System.out.printf(
            "%d\t%d\t%d\t%s\t%d\t%s",
            n, w, m.getChirality(), id, back.getChirality(), back.getIDCode());
        for (int step : new int[] {1, -1}) {
          String s = RootedRingTest.text(n, w, w % n, step);
          parser.setRandomSeed(19);
          var a = parser.parseMolecule(s);
          a.ensureHelperArrays(Molecule.cHelperCIP);
          System.out.printf("\t%s\t%d\t%s", s, a.getChirality(), a.getIDCode());
        }
        System.out.println();
      }
    }
    if (System.out.checkError()) throw new IllegalStateException("output");
  }
}
