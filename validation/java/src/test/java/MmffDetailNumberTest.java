import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.forcefield.mmff.MMFFExternalPositionConstraint;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmffDetailNumberTest {
  // force-010
  private static final boolean PIN = true;

  private static ForceFieldMMFF94 water(String name, double x) throws Exception {
    initialize(name);
    var m = new StereoMolecule();
    m.addAtom(8);
    m.addBond(0, m.addAtom(1), cBondTypeSingle);
    m.addBond(0, m.addAtom(1), cBondTypeSingle);
    m.setAtomX(1, x);
    m.setAtomY(2, 1.0);
    m.ensureHelperArrays(cHelperNeighbours);
    return new ForceFieldMMFF94(m, name);
  }

  private static List<String> ids(StringBuilder rows) {
    var lines = rows.toString().lines().toList();
    assertEquals("no\ttype\tis_property\topt_property\tatoms\tenergy", lines.getFirst());
    return lines.stream().skip(1).map(s -> s.split("\t")[0]).toList();
  }

  @Test
  void zeroRows() throws Exception {
    for (String name : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var f = water(name, 0.969);
      var rows = new StringBuilder();
      double total = f.getTotalEnergy();
      assertEquals(total, f.getTotalEnergy(rows, false));
      assertEquals(PIN ? List.of("1", "2", "2", "3") : List.of("1", "2", "3", "4"), ids(rows));
      var lines = rows.toString().lines().toList();
      assertEquals("bondStretch\t0.969\t0.969\t0,1\t0", lines.get(2).substring(2));
      assertEquals("bondStretch\t1\t0.969\t0,2\t0.51241", lines.get(3).substring(2));
      var m = f.getMMFFMolecule();
      f.addEnergyTerm(new MMFFExternalPositionConstraint(m, 0, new double[] {0, 0, 0}, 4, 0));
      f.addEnergyTerm(new MMFFExternalPositionConstraint(m, 1, new double[] {0, 0, 0}, 4, 0));
      f.addEnergyTerm(new MMFFExternalPositionConstraint(m, 0, new double[] {1, 0, 0}, 4, 0));
      rows.setLength(0);
      assertEquals(2, f.getTotalEnergy(rows, true));
      assertEquals(PIN ? List.of("1", "1") : List.of("1", "2"), ids(rows));
      rows.setLength(0);
      assertEquals(total + 2 * 0.969 * 0.969 + 2, f.getTotalEnergy(rows, false), 1e-12);
      assertEquals(
          PIN
              ? List.of("1", "2", "2", "3", "4", "4", "5")
              : List.of("1", "2", "3", "4", "5", "6", "7"),
          ids(rows));
    }
  }

  @Test
  void nonzeroAndFiltered() throws Exception {
    var f = water(MMFF94, 1.0);
    var rows = new StringBuilder();
    assertEquals(f.getTotalEnergy(), f.getTotalEnergy(rows, false));
    assertEquals(List.of("1", "2", "3", "4"), ids(rows));
    rows.setLength(0);
    assertEquals(0, f.getTotalEnergy(rows, true));
    assertTrue(ids(rows).isEmpty());
    assertEquals(f.getTotalEnergy(), f.getTotalEnergy(null, false));
  }
}
