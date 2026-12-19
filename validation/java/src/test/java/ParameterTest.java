import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.MMFF94;
import static com.actelion.research.chem.forcefield.mmff.Separation.Relation.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.forcefield.mmff.type.Charge;
import com.google.gson.Gson;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class ParameterTest {
  record Example(String id, String smiles, int[] types, double[] formal, double[] partial) {}
  record Cases(String protocol, String pin, String units, List<Example> cases) {}

  private static MMFFMolecule explicit(String smiles) throws Exception {
    var m = Runner.parse(smiles);
    ConformerGenerator.addHydrogenAtoms(m);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(0, m.getImplicitHydrogens());
    return new MMFFMolecule(m);
  }

  // Separate cross-tool replay. Independently calculated expectations stay in types.json.
  public static void main(String[] smiles) throws Exception {
    var t = Tables.newMMFF94(MMFF94);
    for (String s : smiles) {
      var m = explicit(s);
      int n = m.getAllAtoms();
      int[][] order = new int[n][2];
      int[] types = new int[n];
      for (int i = 0; i < n; i++) {
        order[i][0] = m.getAtomicNo(i);
        order[i][1] = order[i][0] == 1 ? m.getConnAtom(i, 0) : -1;
        types[i] = m.getAtomType(i);
      }
      System.out.println(Runner.JSON.toJson(
          List.of(s, order, types, Charge.getFormalCharges(m), Charge.getCharges(t, m))));
    }
  }

  @Test
  void indexedChargesAndConservation() throws Exception {
    var c = new Gson().fromJson(Files.readString(Path.of("../force/types.json")), Cases.class);
    assertEquals("mmff94-charge-v1", c.protocol);
    assertEquals("8b796f0e9e24d0e216baf42419806ed62f863ccf", c.pin);
    assertEquals("elementary charge", c.units);
    assertEquals(List.of("water","benzene","acetate","acetate-reversed","salt"),
        c.cases.stream().map(Example::id).toList());
    var t = Tables.newMMFF94(MMFF94);
    for (var e : c.cases) {
      var m = explicit(e.smiles);
      assertEquals(e.types.length, m.getAllAtoms());
      int net = 0;
      for (int i = 0; i < e.types.length; i++) {
        net += m.getAtomCharge(i);
        assertEquals(e.types[i], m.getAtomType(i), e.id + " atom " + i);
        assertEquals(m.getAtomicNo(i), t.atom.aspec(m.getAtomType(i)));
      }
      assertArrayEquals(e.formal, Charge.getFormalCharges(m), e.id);
      double[] actual = Charge.getCharges(t,m);
      assertArrayEquals(e.partial, actual, 1e-12, e.id);
      assertEquals(net, Arrays.stream(actual).sum(), 1e-12, e.id);
    }
  }

  @Test
  void waterAndAromaticParameters() throws Exception {
    var water = explicit("O");
    var ring = explicit("c1ccccc1");
    assertTrue(ring.isSetRingMMFFAromaticity(0));
    assertTrue(ring.ringIsMMFFAromatic(0));
    assertFalse(explicit("C1CCCCC1").ringIsMMFFAromatic(0));
    for (String name : List.of(MMFF94, ForceFieldMMFF94.MMFF94S, ForceFieldMMFF94.MMFF94SPLUS)) {
      var t = Tables.newMMFF94(name);
      for (int i : new int[] {1,2}) {
        assertEquals(0.969, t.bond.r0(water,0,i));
        assertEquals(7.880, t.bond.kb(water,i,0));
      }
      for (int i=0;i<6;i++) {
        assertTrue(t.atom.arom(ring.getAtomType(i)));
        assertEquals(1.374, t.bond.r0(ring,i,(i+1)%6));
        assertEquals(5.573, t.bond.kb(ring,(i+1)%6,i));
      }
    }
  }

  record Pair(int bond, int low, int high) {}

  private static List<String[]> rows(String file, int count) throws Exception {
    var path = Path.of("../../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94", file);
    var lines = Files.readAllLines(path);
    assertEquals(Integer.toString(count), lines.getFirst());
    assertEquals(count+2, lines.size());
    return lines.stream().skip(2).map(line -> line.split(",")).toList();
  }

  @Test
  void exhaustiveBondChargeLookup() throws Exception {
    var p = new HashMap<Integer,Double>();
    for (String[] r : rows("pbci.csv",99))
      assertNull(p.put(Integer.valueOf(r[0]),Double.valueOf(r[1])));
    var b = new HashMap<Pair,Double>();
    for (String[] r : rows("bci.csv",498)) {
      var key = new Pair(Integer.parseInt(r[0]),Integer.parseInt(r[1]),Integer.parseInt(r[2]));
      assertTrue(key.low <= key.high);
      assertNull(b.put(key,Double.valueOf(r[3])));
    }
    var t = Tables.newMMFF94(MMFF94).chge;
    int hits = 0;
    for (int kind=0;kind<=1;kind++)
      for (int i=1;i<=99;i++)
        for (int j=i;j<=99;j++) {
          var key = new Pair(kind,i,j);
          double delta = b.getOrDefault(key,p.get(j)-p.get(i));
          if (b.containsKey(key)) hits++;
          assertEquals(-delta, t.getPartial(kind,i,j), 0.0, key.toString());
          assertEquals(delta, t.getPartial(kind,j,i), 0.0, key.toString());
        }
    // Bond.getType emits only 0 and 1. Account for all three unreachable CSV rows.
    assertEquals(495,hits);
    var unused = new HashSet<Pair>();
    for (var key : b.keySet()) {
      if (key.bond == 0 || key.bond == 1) continue;
      unused.add(key);
      double observed = t.getPartial(key.bond,key.high,key.low);
      assertEquals(p.get(key.high)-p.get(key.low), observed);
      assertNotEquals(b.get(key).doubleValue(), observed);
    }
    assertEquals(Set.of(new Pair(4,36,58),new Pair(4,37,58),new Pair(4,57,58)), unused);
    assertEquals(498,hits+unused.size());
  }

  @Test
  void electrostaticCutoffAndExclusions() throws Exception {
    var t = Tables.newMMFF94(MMFF94);
    var water = explicit("O");
    var ws = new Separation(water);
    assertEquals(ONE_ONE, ws.get(0,0));
    assertEquals(ONE_TWO, ws.get(1,0));
    assertEquals(ONE_THREE, ws.get(1,2));
    assertTrue(Electrostatic.findIn(t,water,ws).isEmpty());
    var salt = explicit("[Na+].[Cl-]");
    salt.getAtomCoordinates(0).set(0,0,0);
    salt.getAtomCoordinates(1).set(3,4,0);
    var sep = new Separation(salt);
    assertEquals(ONE_X,sep.get(1,0));
    assertTrue(Electrostatic.findIn(t,salt,sep,5,false,1).isEmpty());
    var terms = Electrostatic.findIn(t,salt,sep,Math.nextUp(5.0),false,1);
    assertEquals(1,terms.size());
    assertEquals(-1,terms.getFirst().charge_term);
    assertEquals(-332.0716/5.05,terms.getFirst().getEnergy(new double[]{0,0,0,3,4,0}),1e-12);
  }

  @Test
  void electrostaticModelsAndGradient() throws Exception {
    var m = explicit("[Na+].[Cl-]");
    double[] p = {1,2,3,4,6,3};
    for (boolean distance : new boolean[]{false,true})
      for (var rel : List.of(ONE_X,ONE_FOUR))
        for (double second : new double[]{-1,1}) {
          var term = new Electrostatic(m,0,1,rel,1,second,distance,2);
          int n = distance ? 2 : 1;
          double energy = 332.0716 * second * (rel==ONE_X ? 1 : 0.75) / (2 * Math.pow(5.05,n));
          assertEquals(energy,term.getEnergy(p),1e-12);
          double slope = -n * energy / 5.05;
          double[] g = new double[6];
          term.getGradient(p,g);
          assertArrayEquals(new double[]{-0.6*slope,-0.8*slope,0,0.6*slope,0.8*slope,0},g,1e-12);
          MechanicsTest.derivative(term,p);
          double[] rotated = {0,0,0,-4,3,0};
          assertEquals(energy,term.getEnergy(rotated),1e-12);
          double[] h = new double[6];
          term.getGradient(rotated,h);
          assertArrayEquals(new double[]{-g[1],g[0],g[2],-g[4],g[3],g[5]},h,1e-12);
        }
  }

  @Test
  void rejectsImplicitHydrogensAndUnsupportedAtoms() {
    ForceFieldMMFF94.initialize(MMFF94);
    var methane = Runner.parse("C");
    methane.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(4,methane.getImplicitHydrogens());
    assertThrows(IllegalArgumentException.class, () -> new ForceFieldMMFF94(methane,MMFF94));
    var helium = Runner.parse("[He]");
    helium.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(2,helium.getAtomicNo(0));
    assertThrows(BadAtomTypeException.class, () -> new MMFFMolecule(helium));
  }
}
