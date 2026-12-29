import com.actelion.research.chem.*;
import com.actelion.research.chem.shredder.*;
import java.util.List;

public class StereoStorage {
  static final String[] inputs = {
      "ClC=CCl", "F/C=C/Cl", "F/C=C\\Cl", "F[C@](Cl)(Br)I", "F[C@@](Cl)(Br)I",
      "FC(Cl)=C=C(Br)I", "N[C@@H](C)C(=O)O", "C#C", "C=O", "c1ccccc1", "O=C=O",
      "CC=C", "C=CC=C", "OC=O", "N#CC#N", "ClC(Cl)=C(Cl)Cl"
  };

  public static void main(String[] args) {
    for (String s : inputs)
      for (boolean h : List.of(false, true))
        for (double z : new double[]{0, 4, -2})
          for (boolean tilt : List.of(false, true)) {
            var m = new SmilesParser().parseMolecule(s);
            for (int i = 0; i < m.getAllAtoms(); i++) {
              Coordinates c = m.getAtomCoordinates(i);
              c.z = z + (tilt ? c.x * 0.2 : 0);
            }
            var fs = new Fragmenter3D(1, 100, 100, 0, 0).buildFragments(m, s, h);
            if (fs.size() != 1) throw new AssertionError(s);
            var f = fs.get(0);
            var q = new IDCodeParser(false).getCompactMolecule(f.getIDCode(), f.getIDCoordinates());
            System.out.println(s + " " + h + " " + z + " " + tilt + " " + f.getIDCode() + " "
                + q.getIDCode() + " " + m.getAllAtoms() + " " + q.getAllAtoms() + " "
                + f.getIDCoordinates());
          }
  }
}
