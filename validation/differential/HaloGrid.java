import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;

public class HaloGrid {
  public static void main(String[] args) throws Exception {
    for (int z : new int[] {9, 17, 35, 53})
      for (double angle : new double[] {110, 120, 152, 155, 160, 165, 170, 175, 180})
        for (double cc : new double[] {1.2, 1.34, 1.45, 1.55}) {
          double r = z == 9 ? 1.28 : z == 17 ? 1.64 : z == 35 ? 1.89 : 2.0;
          Molecule3D m = new Molecule3D();
          for (int i : new int[] {6, 6, 6, z}) m.addAtom(i);
          for (int i = 0; i < 3; i++) m.addBond(i, i + 1, 1);
          m.setAtomX(0, -1.47);
          m.setAtomX(2, cc);
          m.setAtomX(3, cc - r * Math.cos(Math.toRadians(angle)));
          m.setAtomY(3, r * Math.sin(Math.toRadians(angle)));
          new BondOrderCalculator(m).calculateBondOrders();
          System.out.println(
              z
                  + " "
                  + angle
                  + " "
                  + cc
                  + " "
                  + m.getBondOrder(0)
                  + " "
                  + m.getBondOrder(1)
                  + " "
                  + m.getBondOrder(2));
        }
  }
}
