import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import java.io.StringReader;
import java.util.*;

class NitroRecords {
  static final String[] ROWS = {
      "C1 -1.5 0 0 C.3", "N1 0 0 0 N.pl3", "O1 0.6 1 0 O.2", "O2 0.6 -1 0 O.2",
      "H1 -1.85 1.02 0 H", "H2 -1.85 -0.51 0.89 H", "H3 -1.85 -0.51 -0.89 H"
  };

  static String record(List<Integer> order, int first, String type, boolean reverse) {
    StringBuilder text = new StringBuilder("""
        @<TRIPOS>MOLECULE
        nitromethane
        7 6
        SMALL
        NO_CHARGES
        @<TRIPOS>ATOM
        """);
    int[] id = new int[7];
    for (int i = 0; i < 7; i++) {
      int atom = order.get(i);
      id[atom] = i + 1;
      text.append(i + 1).append(" ").append(ROWS[atom]).append("\n");
    }
    text.append("@<TRIPOS>BOND\n");
    int j = 0;
    for (int atom : new int[]{1,4,5,6,first,5-first}) {
      int u = id[atom < 2 || atom > 3 ? 0 : 1];
      int v = id[atom];
      String bond = j < 4 ? "1" : type.equals("ar") ? "ar" : type.substring(j-4,j-3);
      text.append(++j).append(" ").append(reverse ? v : u).append(" ")
          .append(reverse ? u : v).append(" ").append(bond).append("\n");
    }
    return text.toString();
  }

  static boolean valid(StereoMolecule mol) {
    mol.ensureHelperArrays(Molecule.cHelperAll);
    if (mol.getAllAtoms()!=7 || mol.getAllBonds()!=6) throw new AssertionError("graph");
    int doubleO = 0, singleO = 0, charge = 0, nitrogen = -1;
    for (int i=0; i<7; i++) if (mol.getAtomicNo(i)==7) nitrogen = i;
    if (nitrogen < 0 || mol.getAtomCharge(nitrogen)!=1 || mol.getOccupiedValence(nitrogen)!=4)
      throw new AssertionError("nitrogen");
    for (int i=0; i<7; i++) {
      int z = mol.getAtomicNo(i), q = mol.getAtomCharge(i);
      charge += q;
      if (z == 8) {
        int bond = mol.getBond(i,nitrogen);
        if (bond < 0 || mol.getConnAtoms(i)!=1) throw new AssertionError("oxygen");
        int order = mol.getBondOrder(bond);
        if (order==2 && q==0) doubleO++;
        if (order==1 && q== -1) singleO++;
      } else if (z!=7 && q!=0) throw new AssertionError("spectator");
    }
    if (charge == 0 && doubleO==1 && singleO==1) return true;
    if (charge == -1 && doubleO==0 && singleO==1) return false;
    throw new AssertionError("unexpected charge pattern");
  }

  static void permutations(List<Integer> order, int pos, int[] results) throws Exception {
    if (pos < 4) {
      for (int j=pos; j<4; j++) {
        Collections.swap(order,pos,j);
        permutations(order,pos+1,results);
        Collections.swap(order,pos,j);
      }
      return;
    }
    for (int first : new int[]{2,3})
      for (boolean reverse : new boolean[]{false,true})
        for (String type : new String[]{"ar","12","21"}) {
          String file = record(order, first, type, reverse);
          try (var reader = new StringReader(file)) {
            var mol = new Mol2FileParser().load("nitro.mol2", reader);
            boolean ok = valid(mol);
            results[(type.equals("ar") ? 0 : 2)+(ok ? 0 : 1)]++;
          }
        }
  }

  public static void main(String[] args) throws Exception {
    int[] counts = new int[4];
    permutations(Arrays.asList(0,1,2,3,4,5,6), 0, counts);
    int[] expected = switch (args[0]) {
      case "pin" -> new int[]{64,32,192,0};
      case "corrected" -> new int[]{96,0,192,0};
      default -> throw new IllegalArgumentException("expected pin or corrected");
    };
    if (!Arrays.equals(counts, expected)) throw new AssertionError(Arrays.toString(counts));
    System.out.println(Arrays.toString(counts));
  }
}
