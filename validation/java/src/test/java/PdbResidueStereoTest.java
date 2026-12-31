import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.pdb.calc.AminoAcids;
import com.actelion.research.chem.io.pdb.parser.AtomRecord;
import java.util.*;
import org.junit.jupiter.api.Test;

class PdbResidueStereoTest {
  private static final boolean PIN = true;

  private static Molecule3D residue(String name, int sign, boolean reverse, boolean useMap) {
    String[] labels = {"CA", "N", "C", "O", "CB"};
    double[][] xyz = {{0,0,0}, {.85,.85,.85}, {-.88,-.88,.88}, {-2.1,-.88,.88}, {-.88,.88,-.88}};
    var rows = new LinkedHashMap<String,AtomRecord>();
    for (int i = 0; i < labels.length; i++) {
      int j = reverse ? labels.length - 1 - i : i;
      String key = labels[j];
      double[] v = xyz[j];
      rows.put(key, new AtomRecord(false, j+1, key, "", 1, name, "A", 1, "",
          sign*v[0], v[1], v[2], 1, 10, key.substring(0,1)));
    }
    return useMap ? AminoAcids.createResidue(name, rows)
        : AminoAcids.createResidue(name, new ArrayList<>(rows.values()));
  }

  private static void check(String names, int expected) {
    for (String name : names.split(" ")) {
      var template = AminoAcids.getStructure(name);
      int[] groups = new int[template.getAllAtoms()];
      for (int i=0; i<groups.length; i++) groups[i] = template.getAtomESRType(i);
      var ids = new HashMap<Integer,String>();
      for (int sign : new int[]{1, -1})
        for (boolean reverse : new boolean[]{false, true})
          for (boolean useMap : new boolean[]{false, true}) {
            var m = residue(name, sign, reverse, useMap);
            m.ensureHelperArrays(Molecule.cHelperCIP);
            int alpha = -1;
            for (int i=0; i<m.getAtoms(); i++)
              if ("CA".equals(m.getAtomName(i))) alpha = i;
            assertTrue(alpha >= 0);
            assertEquals(3, m.getConnAtoms(alpha));
            assertEquals(1, m.getAllHydrogens(alpha));
            assertEquals(expected, m.getAtomESRType(alpha), name);
            int cip = sign == 1 ? Molecule.cAtomCIPParityRorM : Molecule.cAtomCIPParitySorP;
            assertEquals(cip, m.getAtomCIPParity(alpha), name);
            assertEquals(ids.computeIfAbsent(sign, k -> m.getIDCode()), m.getIDCode());
            for (int i=0; i<groups.length; i++) assertEquals(groups[i], template.getAtomESRType(i));
          }
      assertEquals(expected == Molecule.cESRTypeAbs ? 2 : 1, new HashSet<>(ids.values()).size(), name);
    }
  }

  @Test
  void copiedGroup() {
    check("ALA ARG ASP GLN SER TRP", PIN ? Molecule.cESRTypeAnd : Molecule.cESRTypeAbs);
  }

  @Test
  void absoluteControls() {
    // Cysteine lookup has its own pinned discrepancy (pdb-003).
    check("ASN GLU HIS ILE LEU LYS MET PHE PRO THR TYR VAL", Molecule.cESRTypeAbs);
  }
}
