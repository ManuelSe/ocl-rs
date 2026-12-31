import com.actelion.research.chem.*;
import java.io.*;
import java.util.*;

public class CcdBridge {
  public static void main(String[] args) throws IOException {
    BufferedReader in = new BufferedReader(new InputStreamReader(System.in));
    String line;
    while ((line = in.readLine()) != null) {
      for (int reverse = 0; reverse <= 1; reverse++)
        for (int mirror : new int[] {1, -1}) {
          StringTokenizer t = new StringTokenizer(line);
          String key = t.nextToken() + " " + t.nextToken();
          int focus = Integer.parseInt(t.nextToken());
          t.nextToken();
          t.nextToken();
          int n = Integer.parseInt(t.nextToken()), b = Integer.parseInt(t.nextToken());
          StereoMolecule m = new StereoMolecule(n, b);
          int[] map = new int[n];
          for (int i = 0; i < n; i++) map[i] = reverse == 0 ? i : n - 1 - i;
          for (int i = 0; i < n; i++) m.addAtom(6);
          for (int j : map) {
            m.setAtomicNo(j, Integer.parseInt(t.nextToken()));
            m.setAtomX(j, mirror * Double.parseDouble(t.nextToken()));
            m.setAtomY(j, Double.parseDouble(t.nextToken()));
            m.setAtomZ(j, Double.parseDouble(t.nextToken()));
          }
          for (int i = 0; i < b; i++)
            m.addBond(
                map[Integer.parseInt(t.nextToken())],
                map[Integer.parseInt(t.nextToken())],
                Molecule.bondOrderToType(Integer.parseInt(t.nextToken()), false));
          if (t.hasMoreTokens()) throw new IllegalArgumentException();
          m.ensureHelperArrays(Molecule.cHelperRings);
          int j = map[focus];
          Canonizer can =
              new Canonizer(m, Canonizer.COORDS_ARE_3D | Canonizer.CREATE_PSEUDO_STEREO_GROUPS);
          can.setParities();
          String group = "-";
          if (m.isAtomParityPseudo(j)) {
            int id = can.getPseudoTHGroup(j);
            if (id <= 0) throw new AssertionError("group");
            for (int k = 0; k < n; k++)
              if (can.getPseudoTHGroup(map[k]) == id)
                group += "," + k + "=" + m.getAtomParity(map[k]);
          }
          System.out.println(
              key
                  + " "
                  + reverse
                  + " "
                  + mirror
                  + " "
                  + m.getAtomRingSize(j)
                  + " "
                  + m.getAtomRingBondCount(j)
                  + " "
                  + m.isPyramidalBridgeHead(j)
                  + " "
                  + m.isFlatNitrogen(j)
                  + " "
                  + can.getTHParity(j)
                  + " "
                  + m.getAtomParity(j)
                  + " "
                  + m.isAtomParityPseudo(j)
                  + " "
                  + can.getIDCode()
                  + " "
                  + group);
        }
    }
  }
}
