import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class MmffHydrazoneTest {
  private static final boolean PIN = true;
  private static final Tables STANDARD = Tables.newMMFF94(MMFF94);

  private static MMFFMolecule prepare(StereoMolecule m) throws Exception {
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return new MMFFMolecule(m);
  }

  private static MMFFMolecule molecule(String smiles) throws Exception {
    var p = new SmilesParser();
    p.setRandomSeed(5);
    return prepare(p.parseMolecule(smiles));
  }

  private static void nitrogen(MMFFMolecule m, int site, int type, int hType) {
    assertEquals(7, m.getAtomicNo(site));
    assertEquals(type, m.getAtomType(site));
    for (int i = 0; i < m.getAllConnAtoms(site); i++) {
      int a = m.getConnAtom(site, i);
      if (m.getAtomicNo(a) == 1) assertEquals(hType, m.getAtomType(a));
    }
  }

  @Test
  void hydrazones() throws Exception {
    for (String s :
        List.of(
            "C=NN",
            "CC=NN",
            "CC(C)=NN",
            "c1ccccc1C=NN",
            "CC=NN(C)C",
            "C=NN[SiH2]C",
            "C/C=N/NC",
            "C/C=N\\NC",
            "FC(F)=NN",
            "C1CCCCC1=NN")) {
      var m = molecule(s);
      int n = -1;
      for (int i = 0; i < m.getAtoms(); i++)
        if (m.getAtomicNo(i) == 7 && m.getAllConnAtoms(i) == 3) {
          assertEquals(-1, n, s);
          n = i;
        }
      assertTrue(n >= 0, s);
      nitrogen(m, n, PIN ? 8 : 10, PIN ? 23 : 28);
    }
  }

  @Test
  void exclusionsAndPrecedence() throws Exception {
    for (String s :
        List.of("NN", "NNC", "NN=CN", "NN=CO", "NN=CS", "NN=C(C)N", "NN=C(C)O", "NN=C(C)S"))
      nitrogen(molecule(s), 0, 8, 23);
    nitrogen(molecule("N=NN"), 2, 10, 28);
    nitrogen(molecule("C=NNC(=O)C"), 2, 10, 28);
    nitrogen(molecule("C=NNc1ccccc1"), 2, 40, 28);
    nitrogen(molecule("c1ccccc1NN=C"), 6, 40, 28);
    nitrogen(molecule("[NH3+]N=C"), 0, 34, 36);
    nitrogen(molecule("CS(=O)(=O)NN=C"), 4, 43, 28);
    nitrogen(molecule("C=NNC#N"), 2, 43, 28);
  }

  // Signed bond charge increments from bci.csv for C=N–NH–C.
  private static void charges(MMFFMolecule m, int[] at) {
    double nn = PIN ? .053 : .062, nh = PIN ? .36 : .37, nc = PIN ? .27 : .3001;
    double[] q = Charge.getCharges(STANDARD, m);
    assertArrayEquals(new double[q.length], Charge.getFormalCharges(m), 0);
    assertEquals(.45 - 2 * .06, q[at[0]], 1e-14);
    assertEquals(-.45 - nn, q[at[1]], 1e-14);
    assertEquals(nn - nh - nc, q[at[2]], 1e-14);
    assertEquals(nc, q[at[3]], 1e-14);
    assertEquals(0, Arrays.stream(q).sum(), 1e-14);
    int[] counts = new int[4];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      if (m.getAtomicNo(i) != 1) continue;
      int parent = m.getConnAtom(i, 0);
      int which = m.getAtomMapNo(parent) - 1;
      counts[which]++;
      assertEquals(which == 0 ? .06 : which == 2 ? nh : 0, q[i], 1e-14);
    }
    assertArrayEquals(new int[] {2, 0, 1, 3}, counts);
  }

  private static void permutations(String order, String rest) throws Exception {
    if (!rest.isEmpty()) {
      for (int i = 0; i < rest.length(); i++)
        permutations(order + rest.charAt(i), rest.substring(0, i) + rest.substring(i + 1));
      return;
    }
    for (String bonds : List.of("012", "021", "102", "120", "201", "210")) {
      StereoMolecule graph = new StereoMolecule();
      int[] at = new int[4];
      for (char ch : order.toCharArray()) {
        int site = ch - '0';
        at[site] = graph.addAtom(site == 0 || site == 3 ? 6 : 7);
        graph.setAtomMapNo(at[site], site + 1, false);
        graph.getAtomCoordinates(at[site]).set(site, site % 2, 0);
      }
      for (char ch : bonds.toCharArray()) {
        int edge = ch - '0';
        graph.addBond(at[edge], at[edge + 1], edge == 0 ? 2 : 1);
      }
      MMFFMolecule m = prepare(graph);
      for (int i = 0; i < 4; i++) assertEquals(i + 1, m.getAtomMapNo(at[i]));
      assertEquals(3, m.getAtomType(at[0]));
      nitrogen(m, at[1], 9, 27);
      nitrogen(m, at[2], PIN ? 8 : 10, PIN ? 23 : 28);
      assertEquals(1, m.getAtomType(at[3]));
      charges(m, at);
    }
  }

  @Test
  void mappedChargeIncrements() throws Exception {
    permutations("", "0123");
  }

  @Test
  void singleTorsion() throws Exception {
    var m = molecule("C=NNC");
    for (var name : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      Tables t = Tables.newMMFF94(name);
      for (var term :
          List.of(new TorsionAngle(t, m, 0, 1, 2, 3), new TorsionAngle(t, m, 3, 2, 1, 0))) {
        // 0,0,9,10,0 and 0,0,8,9,0 in all three torsion files.
        double barrier = PIN ? 3.6 : 6.0;
        assertEquals(0, term.v1);
        assertEquals(barrier, term.v2);
        assertEquals(0, term.v3);
        for (double angle : new double[] {0, Math.PI / 4, -Math.PI / 4, Math.PI / 2, Math.PI}) {
          double[] p = new double[3 * m.getAllAtoms()];
          p[1] = 1;
          p[6] = p[9] = 1.4;
          p[10] = Math.cos(angle);
          p[11] = Math.sin(angle);
          assertEquals(barrier * Math.pow(Math.sin(angle), 2), term.getEnergy(p), 1e-13);
          double[] gradient = new double[p.length];
          term.getGradient(p, gradient);
          double derivative = p[10] * gradient[11] - p[11] * gradient[10];
          assertEquals(barrier * Math.sin(2 * angle), derivative, 1e-13);
        }
      }
    }
  }

  @Test
  void wholeMolecule() throws Exception {
    // Å, in C, imine N, terminal N, two C-H, two N-H order.
    double[][] pos = {
      {-1.28, 0, 0},
      {0, 0, 0},
      {.7, 1.212, 0},
      {-1.82, .935, 0},
      {-1.82, -.935, 0},
      {1.72, 1.212, .2},
      {.19, 2.09, -.2}
    };
    for (String variant : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      var m = molecule("C=NN");
      assertEquals(7, m.getAllAtoms());
      for (int i = 0; i < pos.length; i++) {
        if (i >= 3) assertEquals(i < 5 ? 0 : 2, m.getConnAtom(i, 0));
        m.getAtomCoordinates(i).set(pos[i][0], pos[i][1], pos[i][2]);
      }
      initialize(variant);
      var field = new ForceFieldMMFF94(m, variant);
      // Pin observations versus RDKit 2025.09.3 CalcEnergy and CalcGrad.
      // The extra static-plus rows do not apply to this graph.
      boolean standard = variant.equals(MMFF94);
      double energy = PIN ? 37.30212838187455 : standard ? 31.23132665733149 : 31.231328861634427;
      double slope = PIN ? .6248237671 : standard ? 1.4899847868942122 : 1.511054161295796;
      assertEquals(energy, field.getTotalEnergy(), 1e-11);
      double[] xyz = field.getCurrentPositions();
      assertEquals(energy, field.getTotalEnergy(xyz), 1e-11);
      double h = 1e-5;
      xyz[8] = h;
      double high = field.getTotalEnergy(xyz);
      xyz[8] = -h;
      double low = field.getTotalEnergy(xyz);
      assertEquals(slope, (high - low) / (2 * h), 2e-8);
      assertEquals(0, field.getCurrentPositions()[8]);
      assertEquals(energy, field.getTotalEnergy(), 1e-11);
    }
  }
}
