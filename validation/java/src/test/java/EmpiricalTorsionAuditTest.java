import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static java.lang.Math.sqrt;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Torsion;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class EmpiricalTorsionAuditTest {
  // In X-bridge-Y the quartet is 0,1,k,last. V1 is zero throughout.
  private record Bridge(String body, int k, int last, int typeJ, int typeK, double v2, double v3) {}

  private static final List<Bridge> BRIDGES = List.of(
      new Bridge("P=P", 2, 3, 75, 75, 6 * 1.25, 0),
      new Bridge("P=N", 2, 3, 75, 62, 2.4 * sqrt(2.5), 0),
      new Bridge("[SiH2][SiH2]", 2, 3, 19, 19, 0, 1.22 / 9),
      new Bridge("[SiH2]P", 2, 3, 19, 26, 0, sqrt(1.22 * 2.4) / 6),
      new Bridge("PC(=C)", 2, 4, 26, 2, .9 * sqrt(2.5), 0),
      new Bridge("PC(=O)", 2, 4, 26, 3, .9 * sqrt(2.5), 0),
      new Bridge("PS(=O)", 2, 4, 26, 17, 1.8 * 1.25, 0),
      new Bridge("PP(=O)(C)", 2, 5, 26, 25, 0, 2.4 / 6),
      new Bridge("SS(=O)", 2, 4, 15, 17, 1.8 * 1.25, 0),
      new Bridge("[SiH2]C(=O)", 2, 4, 19, 3, 0, 0),
      new Bridge("[SiH2]S(=O)", 2, 4, 19, 17, 0, 0),
      new Bridge("[SiH2]P(=O)(C)", 2, 5, 19, 25, 0, sqrt(1.22 * 2.4) / 9),
      new Bridge("S(=O)S(=O)", 3, 5, 17, 17, .9 * 1.25, 0),
      new Bridge("S(=O)P(=O)(C)", 3, 6, 17, 25, 0, 0),
      new Bridge("S(=O)(=O)S(=O)", 4, 6, 18, 17, 0, 0),
      new Bridge("S(=O)(=O)P(=O)(C)", 4, 7, 18, 25, 0, sqrt(.49 * 2.4) / 9),
      new Bridge("C#C", 2, 3, 4, 4, 0, 0));

  @Test void noTableMatch() throws Exception {
    var path = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94");
    var defs = Files.readAllLines(path.resolve("def.csv"));
    for (int t = 11; t <= 14; t++)
      assertEquals(t + "," + t + "," + t + "," + t + ",0", defs.get(t + 1));
    var files = Map.of(
        MMFF94, "torsion", MMFF94S, "94s/torsion", MMFF94SPLUS, "94s/torsionPlus");
    for (var file : files.entrySet()) {
      var table = Tables.newMMFF94(file.getKey()).torsion;
      var rows = Files.readAllLines(path.resolve(file.getValue() + ".csv"));
      assertEquals(rows.size() - 2, table.length());
      var keys = new HashSet<String>();
      for (int i = 0; i < table.length(); i++) {
        var columns = rows.get(i + 2).split(",");
        for (int j = 0; j < 5; j++)
          assertEquals(Integer.parseInt(columns[j]), table.get(i, j));
        keys.add(String.join(",", Arrays.copyOf(columns, 5)));
      }
      for (var b : BRIDGES)
        for (int x : new int[]{0, 11, 12, 13, 14})
          for (int y : new int[]{0, 11, 12, 13, 14}) {
            assertFalse(keys.contains("0," + x + "," + b.typeJ + "," + b.typeK + "," + y));
            assertFalse(keys.contains("0," + y + "," + b.typeK + "," + b.typeJ + "," + x));
          }
    }
  }

  @Test void empiricalCoefficients() throws Exception {
    var tables = List.of(Tables.newMMFF94(MMFF94), Tables.newMMFF94(MMFF94S), Tables.newMMFF94(MMFF94SPLUS));
    String[] end = {"F", "Cl", "Br", "I"};
    int checked = 0;
    for (var b : BRIDGES)
      for (int x = 0; x < 4; x++)
        for (int y = 0; y < 4; y++) {
          String smiles = end[x] + b.body + end[y];
          var source = new SmilesParser().parseMolecule(smiles);
          ConformerGenerator.addHydrogenAtoms(source);
          source.ensureHelperArrays(Molecule.cHelperCIP);
          var m = new MMFFMolecule(source);
          assertEquals(x + 11, m.getAtomType(0), smiles);
          assertEquals(y + 11, m.getAtomType(b.last), smiles);
          assertEquals(b.typeJ, m.getAtomType(1), smiles);
          assertEquals(b.typeK, m.getAtomType(b.k), smiles);
          for (var t : tables)
            for (int[] q : new int[][]{{0, 1, b.k, b.last}, {b.last, b.k, 1, 0}}) {
              assertEquals(0, Torsion.getType(t, m, q[0], q[1], q[2], q[3]), smiles);
              var k = t.torsion.getForceConstants(m, q[0], q[1], q[2], q[3]);
              assertEquals(0, k.v1, smiles);
              assertEquals(b.v2, k.v2, 3 * Math.ulp(b.v2), smiles);
              assertEquals(b.v3, k.v3, 3 * Math.ulp(b.v3), smiles);
              k.v1 = 99;
              var term = new TorsionAngle(t, m, q[0], q[1], q[2], q[3]);
              assertEquals(0, term.v1);
              assertEquals(k.v2, term.v2);
              assertEquals(k.v3, term.v3);
              assertEquals(b.v2 != 0 || b.v3 != 0, term.nonZero());
              checked++;
            }
        }
    assertEquals(1632, checked);
  }

  @Test void coefficientRecords() {
    var t = Tables.newMMFF94(MMFF94).torsion;
    var zero = t.new Kb();
    var k = t.new Kb(-1.5, 2.25, -0.0);
    assertEquals("0.0,0.0,0.0", zero.toString());
    assertEquals("-1.5,2.25,-0.0", k.toString());
    var first = t.get(0);
    first.v1 = Double.NaN;
    assertTrue(Double.isFinite(t.get(0).v1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> t.get(-1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> t.get(t.length()));
  }
}
