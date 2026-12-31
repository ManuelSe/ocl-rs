import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.*;
import java.util.*;

public class AxisSpace {
  private static StereoMolecule biaryl(double angle, int... substituents) {
    var m = new StereoMolecule();
    for (int i = 0; i < 12; i++) m.addAtom(6);
    for (int ring = 0; ring < 2; ring++) {
      int base = ring * 6;
      for (int i = 0; i < 6; i++) {
        position(m, base + i, ring, i, 1.4, angle);
        m.addBond(base + i, base + (i + 1) % 6, i % 2 == 0 ? cBondTypeDouble : cBondTypeSingle);
      }
    }
    m.addBond(0, 6, cBondTypeSingle);
    for (int j = 0; j < 4; j++)
      if (substituents[j] != 0) {
        int i = j % 2 == 0 ? 1 : 5;
        int site = m.addAtom(substituents[j]);
        position(m, site, j / 2, i, 2.9, angle);
        m.addBond(6 * (j / 2) + i, site, cBondTypeSingle);
      }
    return m;
  }

  private static void position(
      StereoMolecule m, int atom, int ring, int i, double r, double theta) {
    double phi = i * Math.PI / 3;
    double x = (ring == 0 ? -1 : 1) * (2.15 - r * Math.cos(phi));
    double lateral = r * Math.sin(phi);
    m.getAtomCoordinates(atom)
        .set(x, lateral * Math.cos(ring * theta), lateral * Math.sin(ring * theta));
  }

  public static void main(String[] args) {
    for (int mode : new int[] {0, Canonizer.DISTINGUISH_RACEMIC_OR_GROUPS})
      for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
        for (boolean sep : new boolean[] {false, true}) {
          int issues = 0;
          Map<Integer, Set<String>> sets = new TreeMap<>();
          Set<String> all = new HashSet<>();
          for (int mask = 0; mask < 16; mask++)
            for (int seed : new int[] {0, 1, 2}) {
              StereoMolecule m = new StereoMolecule();
              for (int j = 0; j < 4; j++) {
                StereoMolecule z =
                    biaryl(
                        ((mask >> j & 1) * 2 - 1) * Math.PI / 2, (j % 2 == 0 ? 35 : 7), 17, 53, 9);
                z.translateCoords(j * 15, 0);
                m.addMolecule(z);
              }
              Random r = new Random(seed);
              if (seed != 0)
                for (int j = m.getAllAtoms() - 1; j > 0; j--) m.swapAtoms(j, r.nextInt(j + 1));
              m.ensureHelperArrays(cHelperCIP);
              int g = 0, axes = 0;
              for (int b = 0; b < m.getBonds(); b++)
                if (m.isBINAPChiralityBond(b)) {
                  axes++;
                  m.setBondESR(b, t, sep ? g++ : 0);
                }
              RepeatedAxes.need(axes == 4);
              Canonizer c = new Canonizer(m, mode);
              String id = c.getIDCode();
              int k = Integer.bitCount(mask & 5) * 3 + Integer.bitCount(mask & 10);
              if (t == cESRTypeAnd || mode == 0) k = sep ? 0 : Math.min(8 - k, k);
              all.add(id);
              sets.computeIfAbsent(k, a -> new HashSet<>()).add(id);
              for (StereoMolecule copy :
                  new StereoMolecule[] {
                    c.getCanMolecule(),
                    new IDCodeParser(false).getCompactMolecule(id, c.getEncodedCoordinates())
                  }) {
                copy.ensureHelperArrays(cHelperCIP);
                if (!id.equals(new Canonizer(copy, mode).getIDCode())) issues++;
              }
            }
          System.out.printf(
              "%d-%d-%b expected=%d seen=%d splits=%d replay=%d%n",
              mode,
              t,
              sep,
              sets.size(),
              all.size(),
              sets.values().stream().filter(s -> s.size() > 1).count(),
              issues);
        }
  }
}
