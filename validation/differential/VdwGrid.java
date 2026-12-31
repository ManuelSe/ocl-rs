import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.Arrays;

/** Isolated parameter injection. Do not reuse this molecule in a field. */
public class VdwGrid {
  public static void main(String[] args) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(19);
    var mol = new MMFFMolecule(parser.parseMolecule("[Na+].[Cl-]"));
    var table = Tables.newMMFF94(ForceFieldMMFF94.MMFF94);
    var field = MMFFMolecule.class.getDeclaredField("mAtomTypes");
    field.setAccessible(true);
    int[] types = (int[]) field.get(mol);
    if (types.length != 2) throw new AssertionError();
    int[] saved = types.clone();
    try {
      for (int i = 1; i <= 99; i++) {
        if (83 <= i && i <= 86) continue;
        for (int j = 1; j <= 99; j++) {
          if (83 <= j && j <= 86) continue;
          types[0] = i;
          types[1] = j;
          var term = new VanDerWaals(table, mol, 0, 1);
          System.out.println(
              term.a1t
                  + " "
                  + term.a2t
                  + " "
                  + term.da1
                  + " "
                  + term.da2
                  + " "
                  + term.rstar_ij
                  + " "
                  + term.well_depth);
          for (int k : new int[] {1, 2, 3, 4, 6, 8, 16}) {
            double t = k / 8.;
            double[] pos = {1, -2, 4, 1 + 2 * t, -2 - 3 * t, 4 + 6 * t};
            var before = pos.clone();
            double[] g = {1, -2, 3, -4, 5, -6};
            var energy = term.getEnergy(pos);
            term.getGradient(pos, g);
            if (!Arrays.equals(before, pos)) throw new AssertionError("positions changed");
            StringBuilder row = new StringBuilder();
            row.append(k).append(' ').append(energy);
            for (double v : g) row.append(' ').append(v);
            System.out.println(row);
          }
        }
      }
    } finally {
      System.arraycopy(saved, 0, types, 0, 2);
    }
    if (System.out.checkError()) throw new IllegalStateException("capture");
  }
}
