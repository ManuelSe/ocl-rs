import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

/** Additional screen for newly unstable IDCodes in the nested stereo proposal. */
public class EightLeafGroups {
  static StereoMolecule draw(int mask, int key, int first, boolean mixed, int seed) {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(621);
    String spectator = mask < 0 ? ".F[C@H](Br)I" : "";
    var m = parser.parseMolecule("Br" + ReviewMirrors.tree(0, 8, key) + spectator);
    m.ensureHelperArrays(cHelperCIP);
    int n = 0;
    for (int atom = 0; atom < m.getAtoms(); atom++) {
      if (m.getAtomicNo(atom) != 9) continue;
      boolean second = ((1 << n++) & mask) == 0;
      if (mask < 0 && n < 9) continue;
      m.setAtomESR(m.getConnAtom(atom, 0), second && mixed ? cESRTypeOr : cESRTypeAnd,
          second ? 1 - first : first);
    }
    if (n != (mask < 0 ? 9 : 8)) throw new AssertionError("leaf count");
    ReviewMirrors.permute(m, seed);
    m.invalidateHelperArrays(cHelperCIP);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static int spectatorChecks() {
    int count = 0;
    for (String arm : List.of("C", "[2H]"))
      for (int key : new int[] {0, 1, 3, 90})
        for (int mask : new int[] {3, 5, 53, 85, 255}) {
          var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
          parser.setRandomSeed(621);
          String extra = "." + arm + "C(" + arm + ")(Cl)Br";
          var m = parser.parseMolecule("Br" + ReviewMirrors.tree(0, 8, key) + extra);
          m.ensureHelperArrays(cHelperCIP);
          int n = 0;
          for (int i = 0; i < m.getAtoms(); i++)
            if (m.getAtomicNo(i) == 9)
              m.setAtomESR(m.getConnAtom(i, 0), cESRTypeAnd, ((1 << n++) & mask) == 0 ? 1 : 0);
          int x = m.getAtoms() - 4;
          m.setBondType(m.getBond(x, x + 2), cBondTypeUp);
          m.invalidateHelperArrays(cHelperCIP);
          m.ensureHelperArrays(cHelperSymmetryStereoHeterotopicity);
          if (m.getSymmetryRank(x - 1) == m.getSymmetryRank(x + 1))
            throw new AssertionError("lost spectator distinction");
          count++;
        }
    return count;
  }

  public static void main(String[] args) {
    int rows = 0, failures = 0;
    for (int mask : new int[] {-1, 1, 3, 5, 9, 15, 17, 24, 53, 85, 105, 127, 255})
      for (boolean mixed : new boolean[] {false, true}) {
        if (mixed && (mask == -1 || mask == 255)) continue;
        for (int key : new int[] {0, 1, 3, 5, 9, 15, 17, 18, 22, 24, 30, 43, 45, 53, 60,
            85, 90, 101, 105, 111, 123, 144, 170, 183, 192, 240, 255}) {
          var m = draw(mask, key, 0, mixed, 0);
          String id = m.getIDCode();
          int drift = id.equals(new IDCodeParser().getCompactMolecule(id).getIDCode()) ? 0 : 1;
          int rename = id.equals(draw(mask, key, 1, mixed, 0).getIDCode()) ? 0 : 1;
          int order = 0, inversion = 0;
          for (int seed = 1; seed <= 4; seed++)
            if (!id.equals(draw(mask, key, 0, mixed, seed).getIDCode())) order++;
          if (mask > 0)
            for (int flip : new int[] {mask, 255 ^ mask, 255})
              if (!id.equals(draw(mask, key ^ flip, 0, mixed, 0).getIDCode())) inversion++;
          System.out.printf("%d-%s-%d %d %d %d %d%n", mask, mixed, key, inversion, order, drift, rename);
          failures += inversion + order + drift + rename;
          rows++;
        }
      }
    System.err.printf("rows %d failures %d spectator checks %d%n", rows, failures, spectatorChecks());
    if (rows != 648 || (failures != 0 && !Arrays.equals(args, new String[] {"observe"})))
      throw new AssertionError();
  }
}
