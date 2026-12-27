import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionStateTest {
  private static final boolean PIN = true;

  private static StereoMolecule m(String text) {
    var parser = new SmilesParser();
    parser.setRandomSeed(92);
    return parser.parseMolecule(text);
  }

  private static Reaction pair(StereoMolecule a, StereoMolecule b) {
    return new Reaction(new StereoMolecule[]{a,b}, 1);
  }

  @Test
  void fragmentPrecedence() {
    var r = new Reaction();
    r.setFragment(true);
    assertTrue(r.isFragment());
    r.addReactant(m("CC"));
    assertEquals(PIN, r.isFragment());
    r.addProduct(m("CO"));
    r.setFragment(true);
    Reaction[] snapshots = {new Reaction(r), pair(new StereoMolecule(r.getReactant(0)),
        new StereoMolecule(r.getProduct(0))), r};
    for (var x : snapshots) {
      x.getReactant(0).setFragment(false);
      assertTrue(x.isFragment());
      x.getProduct(0).setFragment(false);
      assertEquals(PIN, x.isFragment());
    }
  }

  @Test
  void flagsAndClear() {
    var r = new Reaction("start");
    r.addCatalyst(m("O"));
    r.addReactant(m("N"));
    r.addProduct(m("C"));
    r.setDrawingObjects(new DrawingObjectList());
    assertFalse(r.isEmpty());
    assertFalse(r.isFragment());
    r.setFragment(true);
    assertTrue(r.isFragment());
    assertTrue(r.getReactant(0).isFragment());
    assertTrue(r.getProduct(0).isFragment());
    assertFalse(r.getCatalyst(0).isFragment());
    r.setName("second");
    r.clear();
    assertTrue(r.isEmpty());
    assertEquals(0, r.getMolecules());
    assertEquals(0, r.getCatalysts());
    assertEquals(0, r.getHighestMapNo());
    assertNull(r.getDrawingObjects());
    assertEquals("second", r.getName());
    assertTrue(r.isFragment());
    r.setFragment(false);
    assertFalse(r.isFragment());
  }

  private static StereoMolecule segment(double x, double y, double length) {
    var m = m("CC");
    m.getAtomCoordinates(0).set(x,y,0);
    m.getAtomCoordinates(1).set(x+length,y,0);
    return m;
  }

  @Test
  void layout() {
    for (int sign : new int[]{-1,1}) {
      for (double[] offset : new double[][]{{3,0},{0,2},{1,1},{20,20}}) {
        double x = offset[0] * sign, y = offset[1] * sign;
        boolean far = Math.abs(x) == 20;
        boolean pinned = !far || sign == 1;
        var r = pair(segment(0,0,1), segment(x,y,1));
        assertEquals(PIN ? pinned : far, r.isReactionLayoutRequired());
      }
    }
    // A long segment ending only one unit before the next one.
    var chain = m("CCCCCCCCCC");
    for (int i=0; i<10; i++) chain.getAtomCoordinates(i).set(i,0,0);
    assertEquals(PIN, pair(chain, segment(10,1,1)).isReactionLayoutRequired());
  }

  @Test
  void bounds() {
    assertFalse(new Reaction().isReactionLayoutRequired());
    assertEquals(Molecule.getDefaultAverageBondLength(), new Reaction().getAverageBondLength());
    var a = segment(0,0,1);
    assertTrue(pair(a,segment(1,0,1)).isReactionLayoutRequired());
    assertTrue(pair(a,segment(.5,0,1)).isReactionLayoutRequired());
    assertFalse(pair(a,segment(2,1,1)).isReactionLayoutRequired());
    assertFalse(pair(a,new StereoMolecule()).isReactionLayoutRequired());
    assertTrue(pair(a,segment(10,10,1)).isReactionLayoutRequired());
    var chain = m("CCC");
    for (int i=0; i<3; i++) chain.getAtomCoordinates(i).set(2*i,0,0);
    Reaction r = pair(a, chain);
    r.addCatalyst(segment(0,0,10));
    assertEquals(5.0/3, r.getAverageBondLength(), 1e-12);
  }

  @Test
  void participantEdit() {
    for (boolean warm : new boolean[]{false,true}) {
      Reaction r = pair(m("[CH3:1][OH:2]"), m("[CH2:1]=[O:2]"));
      assertEquals(2, r.getHighestMapNo());
      for (int i=0; i<2; i++) {
        var a = r.getMolecule(i);
        a.setAtomMapNo(1,6,false);
        if (warm) a.ensureHelperArrays(Molecule.cHelperCIP);
      }
      assertEquals(PIN ? 2 : 6, r.getHighestMapNo());
      assertEquals(6, new Reaction(r).getHighestMapNo());
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, r::getReactionCenterMapNos);
      else assertArrayEquals(new boolean[]{false,true,false,false,false,false,true}, r.getReactionCenterMapNos());
      for (int i=0; i<2; i++) r.getMolecule(i).removeAtomMapping(false);
      assertEquals(PIN ? 2 : 0, r.getHighestMapNo());
    }
  }

  @Test
  void sideLocations() {
    var r = pair(m("[CH3:1][OH:2]"), m("[CH2:1]=[O:2]"));
    assertEquals(2, r.getHighestMapNo());
    r.addReactant(m("[NH3:6]"),0);
    r.addProduct(m("[NH3:6]"),1);
    r.addCatalyst(m("[Na+:9]"));
    assertEquals(6, r.getHighestMapNo());
    int[] member = new int[7], index = new int[7];
    r.assignReactantAtomsToMapNos(member,index);
    assertArrayEquals(new int[]{-1,1,1,-1,-1,-1,0}, member);
    assertArrayEquals(new int[]{-1,0,1,-1,-1,-1,0}, index);
    r.assignProductAtomsToMapNos(member,index);
    assertArrayEquals(new int[]{-1,0,0,-1,-1,-1,1}, member);
    assertArrayEquals(new int[]{-1,0,1,-1,-1,-1,0}, index);
    Reaction merged = r.getMergedCopy();
    assertEquals(1, merged.getReactants());
    assertEquals(1, merged.getProducts());
    assertEquals(0, merged.getCatalysts());
    assertEquals(3, merged.getReactant(0).getAllAtoms());
    assertEquals(6, merged.getProduct(0).getAtomMapNo(2));
    merged.getReactant(0).setAtomMapNo(0,7,false);
    assertEquals(6, r.getReactant(0).getAtomMapNo(0));
  }

  @Test
  void centerProjection() {
    Reaction r = pair(m("[CH3:1]Br"),m("[CH3:1]O"));
    boolean[] flags = r.getReactionCenterMapNos();
    assertArrayEquals(new boolean[]{false,true},flags);
    for (int mask=0; mask<4; mask++) for (int side=0; side<2; side++) {
      boolean[] selected = (mask & 1)==0 ? null : new boolean[2];
      int[] order = (mask & 2)==0 ? null : new int[2];
      assertEquals(2, r.getReactionCenterAtoms(side, flags, selected, order));
      if (selected!=null) assertArrayEquals(new boolean[]{true,true},selected);
      if (order!=null) assertArrayEquals(new int[]{0,1},order);
    }
  }

  private static StereoMolecule stereo(boolean allene, int bits) {
    String left = (bits & 1) == 0 ? "[F:1]" : "[Cl:3]";
    String other = (bits & 1) == 0 ? "[Cl:3]" : "[F:1]";
    String right = (bits & 2) == 0 ? "[Br:5]" : "[I:6]";
    String last = (bits & 2) == 0 ? "[I:6]" : "[Br:5]";
    String wind = (bits & 4) == 0 ? "@" : "@@";
    String slash = (bits & 4) == 0 ? "/" : "\\";
    return m(allene ? left + "[C:2](" + other + ")=[C" + wind + ":7]=[C:4](" + right + ")" + last
        : left + slash + "[C:2](" + other + ")=[C:4](/" + right + ")" + last);
  }

  private static void compare(boolean allene, boolean exchanged) {
    for (int a=0; a<8; a++) for (int b=0; b<8; b++) {
      int changes = a ^ b;
      boolean odd = Integer.bitCount(changes & 3) == 1;
      if (exchanged != odd) continue;
      boolean inverted = (Integer.bitCount(changes) & 1) == 1;
      for (int level : new int[]{Molecule.cHelperNeighbours, Molecule.cHelperParities, Molecule.cHelperCIP}) {
        var r = pair(stereo(allene, a), stereo(allene, b));
        for (int i=0; i<2; i++) r.getMolecule(i).ensureHelperArrays(level);
        boolean[] flags = new boolean[allene ? 8 : 7];
        if (PIN ? (changes & 4) != 0 : inverted) {
          if (allene) flags[7] = true;
          else flags[2] = flags[4] = true;
        }
        assertArrayEquals(flags, r.getReactionCenterMapNos(), a + " -> " + b);
        assertEquals(!inverted, r.getReactant(0).getIDCode().equals(r.getProduct(0).getIDCode()));
      }
    }
  }

  @Test
  void alkeneOrder() {
    compare(false, true);
  }

  @Test
  void alkeneControls() {
    compare(false, false);
  }

  @Test
  void alleneOrder() {
    compare(true, true);
  }

  @Test
  void alleneControls() {
    compare(true, false);
  }
}
