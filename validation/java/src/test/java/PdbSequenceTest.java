import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.PDBFileParser;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbSequenceTest {
  private static final boolean PIN = true;
  private static final String[] NAMES = {" N  ", " CA ", " C  ", " O  "};
  private static final double[][] XY = {
    {0, 0}, {1.45, 0}, {2, 1.4}, {1.25, 2.4}, {3.33, 1.4}, {4.1, 2.6}, {5.59, 2.5}, {6.24, 3.5}
  };

  static boolean link(
      boolean cif,
      String first,
      String second,
      int a,
      int b,
      boolean reverseIDs,
      boolean breakChain,
      boolean distant)
      throws Exception {
    var text = new StringBuilder();
    if (cif) {
      text.append("loop_\n");
      String fields =
          "group_PDB id label_atom_id label_alt_id label_seq_id auth_comp_id auth_asym_id"
              + " auth_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv"
              + " type_symbol";
      for (String name : fields.split(" ")) text.append("_atom_site.").append(name).append('\n');
    }
    for (int i = 0; i < 8; i++) {
      boolean start = i < 4;
      String code = start ? first : second;
      int number = start ? a : b;
      int id = reverseIDs ? (i + 4) % 8 + 1 : i + 1;
      String atom = NAMES[i % 4];
      String element = atom.trim().substring(0, 1);
      double x = XY[i][0] + (!start && distant ? 8 : 0);
      double y = XY[i][1];
      if (cif)
        text.append(
            String.format(
                Locale.ROOT,
                "ATOM %d %s . %d GLY A %d %s %.3f %.3f 1 1 18 %s\n",
                id,
                atom.trim(),
                start ? 1 : 2,
                number,
                code.isEmpty() ? "?" : code,
                x,
                y,
                element));
      else {
        if (i == 4 && breakChain) text.append("TER\n");
        text.append(
            String.format(
                Locale.ROOT,
                "ATOM  %5d %4s GLY A%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s  \n",
                id,
                atom,
                number,
                code,
                x,
                y,
                1.,
                1.,
                18.,
                element));
      }
    }
    text.append(cif ? "#\n" : "TER\nEND\n");
    try (var reader = new BufferedReader(new StringReader(text.toString()))) {
      var entry = cif ? MMCIFParser.parse(reader) : new PDBFileParser().parse(reader);
      var mol = entry.extractMols(false, false).get("protein").get(0);
      mol.ensureHelperArrays(Molecule.cHelperCIP);
      int c = -1, n = -1;
      for (int i = 0; i < mol.getAtoms(); i++) {
        if (mol.getAtomSequence(i) == (reverseIDs ? 7 : 3)) c = i;
        if (mol.getAtomSequence(i) == (reverseIDs ? 1 : 5)) n = i;
      }
      assertTrue(c >= 0 && n >= 0);
      assertEquals(6, mol.getAtomicNo(c));
      assertEquals(7, mol.getAtomicNo(n));
      int bond = mol.getBond(c, n);
      if (bond >= 0) assertEquals(1, mol.getBondOrder(bond));
      return bond >= 0;
    }
  }

  @Test
  void insertedFirst() throws Exception {
    var observed =
        List.of(
            link(false, "A", "", 7, 7, false, false, false),
            link(false, "B", "A", 7, 7, false, false, false),
            link(true, "A", "", 7, 7, false, false, false),
            link(true, "B", "A", 7, 7, true, false, false));
    assertEquals(Collections.nCopies(4, !PIN), observed);
  }

  @Test
  void boundaries() throws Exception {
    for (boolean cif : new boolean[] {false, true}) {
      assertTrue(link(cif, "", "A", 7, 7, false, false, false));
      assertTrue(link(cif, "", "", 7, 8, false, false, false));
      assertFalse(link(cif, "A", "", 7, 7, false, false, true));
    }
    assertFalse(link(false, "A", "", 7, 7, false, true, false));
  }
}
