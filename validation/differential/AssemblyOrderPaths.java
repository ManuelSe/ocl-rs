import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.io.pdb.parser.StructureAssembler.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.util.*;

/** Synthetic PDB records only. Coordinates in this probe are in the OCL frame, in angstroms. */
public class AssemblyOrderPaths {
  private enum Path {
    FIRST,
    SECOND,
    CLEAR,
    LOW_ANGLES,
    ISOLATED_NEIGHBOR,
    DISTANT_ZINC,
    GOOD_ANGLES
  }

  private record Site(
      String residue,
      int sequence,
      String element,
      double x,
      double y,
      double z,
      String group,
      int charge,
      int hydrogens) {
    String line(int serial, int offset) {
      return String.format(
          Locale.ROOT,
          "%-6s%5d %4s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  \n",
          residue.equals("UNK") ? "ATOM" : "HETATM",
          serial,
          element,
          residue,
          sequence,
          x + offset,
          -y - offset,
          -z - offset,
          1.,
          15.,
          element);
    }
  }

  private static String link(int a, int b) {
    return String.format(Locale.ROOT, "CONECT%5d%5d\nCONECT%5d%5d\n", a, b, b, a);
  }

  private final TreeMap<Integer, Site> sites = new TreeMap<>();
  private final Map<Set<Integer>, Integer> bonds = new HashMap<>();
  private String connects = "";

  private AssemblyOrderPaths(Path path, boolean metalFirst, boolean explicit, boolean assign) {
    if (path == Path.FIRST || path == Path.SECOND || path == Path.CLEAR) {
      int n = metalFirst ? 3 : 2, zn = 5 - n;
      // The amine has two ideal H directions. CLEAR is the unoccupied third direction.
      int charge = path == Path.CLEAR ? 0 : -1;
      double y = path == Path.FIRST ? 0 : path == Path.SECOND ? 1.714 : -1.714;
      double z = path == Path.FIRST ? 1.980 : -.990;
      sites.put(1, new Site("UNK", 1, "C", -20, 0, 0, PROTEIN_GROUP, 0, 4));
      sites.put(n, new Site("LIG", 2, "N", 0, 0, 0, LIGAND_GROUP, charge, 2 + charge));
      sites.put(4, new Site("LIG", 2, "C", -1.470, 0, 0, LIGAND_GROUP, 0, 3));
      sites.put(zn, new Site("ZN", 3, "ZN", .701, y, z, LIGAND_GROUP, 0, 0));
      bonds.put(Set.of(n, 4), cBondTypeSingle);
      bonds.put(Set.of(n, zn), cBondTypeMetalLigand);
      connects = link(n, 4) + (explicit ? link(n, zn) : "");
    } else {
      int o = metalFirst ? 5 : 4, zn = 9 - o;
      boolean isolated = path == Path.ISOLATED_NEIGHBOR;
      boolean close = path == Path.LOW_ANGLES || isolated;
      boolean planar = isolated || path == Path.GOOD_ANGLES;
      String group = close ? LIGAND_GROUP : planar && assign ? PROTEIN_GROUP : SOLVENT_GROUP;
      sites.put(1, new Site("UNK", 1, "O", 2.730, 0, 0, PROTEIN_GROUP, 0, 2));
      sites.put(2, new Site("UNK", 2, "O", -1.365, 2.364, 0, PROTEIN_GROUP, 0, 2));
      sites.put(
          3,
          new Site(
              isolated ? "HOH" : "UNK",
              3,
              "O",
              planar ? -1.365 : 0,
              planar ? -2.364 : 0,
              planar ? 0 : 2.730,
              isolated ? SOLVENT_GROUP : PROTEIN_GROUP,
              0,
              2));
      sites.put(o, new Site("HOH", 4, "O", 0, 0, 0, group, 0, 2));
      sites.put(zn, new Site("ZN", 5, "ZN", 0, 0, close ? -2.1 : -7, LIGAND_GROUP, 0, 0));
      if (close) {
        bonds.put(Set.of(o, zn), cBondTypeMetalLigand);
        if (explicit) connects = link(o, zn);
      }
    }
  }

  private String check(boolean reversed, boolean detach, boolean assign, int offset, int helper)
      throws Exception {
    StringBuilder input = new StringBuilder();
    sites.forEach((id, site) -> input.append(site.line(id, offset)));
    var entry =
        new PDBFileParser().parse(new BufferedReader(new StringReader(input + connects + "END\n")));
    if (reversed) Collections.reverse(entry.getAtomRecords());
    var groups = entry.extractMols(detach, assign);
    Set<Integer> seen = new HashSet<>();
    Set<String> kinds = new HashSet<>();
    Map<Set<Integer>, Integer> actual = new HashMap<>();
    boolean split = false, placement = true, protonation = true;
    for (var group : groups.entrySet())
      for (Molecule3D m : group.getValue()) {
        if (!kinds.add(group.getKey())) split = true;
        if (m.isCovalentLigand()) throw new AssertionError("spurious covalent ligand");
        m.ensureHelperArrays(helper);
        for (int i = 0; i < m.getAllAtoms(); i++) {
          int id = m.getAtomSequence(i);
          Site s = sites.get(id);
          if (s == null
              || !seen.add(id)
              || !s.element.equalsIgnoreCase(m.getAtomLabel(i))
              || !s.residue.equals(m.getAtomAmino(i))
              || !(Math.abs(m.getAtomX(i) - offset - s.x) < 1e-6
                  && Math.abs(m.getAtomY(i) - offset - s.y) < 1e-6
                  && Math.abs(m.getAtomZ(i) - offset - s.z) < 1e-6))
            throw new AssertionError("serial, label, residue or coordinate mismatch at " + id);
          placement &= group.getKey().equals(s.group);
          protonation &= m.getAtomCharge(i) == s.charge && m.getImplicitHydrogens(i) == s.hydrogens;
        }
        for (int b = 0; b < m.getAllBonds(); b++) {
          int a = m.getAtomSequence(m.getBondAtom(0, b));
          int c = m.getAtomSequence(m.getBondAtom(1, b));
          int type = m.getBondType(b);
          if (actual.put(Set.of(a, c), type) != null
              || m.getBondOrder(b) != (type == cBondTypeMetalLigand ? 0 : 1))
            throw new AssertionError("duplicate or wrong order " + a + " " + c);
        }
      }
    if (!seen.equals(sites.keySet())) throw new AssertionError("lost atom");
    if (split) return "split";
    if (!placement) return "group";
    if (!bonds.equals(actual)) return "edges";
    if (!protonation) return "charge/H";
    return "pass";
  }

  public static void main(String[] args) throws Exception {
    boolean[] values = {false, true};
    int total = 0, pass = 0;
    for (Path path : Path.values()) {
      var counts = new TreeMap<String, Integer>();
      boolean control = path == Path.DISTANT_ZINC || path == Path.GOOD_ANGLES;
      for (boolean metalFirst : values)
        for (boolean explicit : control ? new boolean[] {false} : values)
          for (boolean assign : values) {
            var test = new AssemblyOrderPaths(path, metalFirst, explicit, assign);
            for (boolean reversed : values)
              for (boolean detach : values) {
                String previous = null;
                for (int offset : new int[] {0, 5})
                  for (int helper :
                      new int[] {cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP}) {
                    String outcome = test.check(reversed, detach, assign, offset, helper);
                    if (previous != null && !outcome.equals(previous))
                      throw new AssertionError(path + " changed with translation or helper level");
                    previous = outcome;
                    counts.merge(outcome, 1, Integer::sum);
                    total++;
                    if (outcome.equals("pass")) pass++;
                  }
              }
          }
      System.out.println(path + " " + counts);
    }
    System.out.println("pass " + pass + "/" + total);
    if (pass != total && !Arrays.equals(args, new String[] {"observe"}))
      throw new AssertionError("assembly differences");
  }
}
