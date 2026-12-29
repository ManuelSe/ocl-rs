import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.IdoScore;
import com.actelion.research.chem.forcefield.AbstractForceField;
import com.actelion.research.chem.interactions.statistics.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.openmolecules.chem.interaction.AtomClassifier;

class DockPreparationTest {
  private static final boolean OLD_STATE = true; // docking-001
  @TempDir Path temp;

  private static StereoMolecule parse(String text) {
    var m = new SmilesParser().parseMolecule(text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void chargeAndHydrogenOrder() {
    var salt = parse("C[N+](C)(C)C.CC(=O)O");
    salt.setAtomCharge(1,0);
    for (int pass=0;pass<2;pass++) {
      DockingUtils.repairMolecule3D(salt);
      assertEquals(9,salt.getAtoms());
      assertEquals(24,salt.getAllAtoms());
      for (int i=0;i<9;i++) {
        assertEquals(i==1 ? 1 : i==8 ? -1 : 0,salt.getAtomCharge(i));
        assertEquals(0,salt.getImplicitHydrogens(i));
        assertEquals(Set.of(0,2,3,4,5).contains(i) ? 3 : 0,salt.getAllHydrogens(i));
      }
    }
    // The repair heuristic treats every singly occupied neutral O as an anion.
    var heavyOnly = parse("CO");
    DockingUtils.repairMolecule3D(heavyOnly);
    assertEquals(-1,heavyOnly.getAtomCharge(1));
    assertEquals(5,heavyOnly.getAllAtoms());
    var alcohol = parse("CO");
    for (int pass=0;pass<2;pass++) {
      DockingUtils.addImplicitHydrogens(alcohol);
      DockingUtils.repairMolecule3D(alcohol);
      assertEquals(6,alcohol.getAllAtoms());
      assertEquals(1,alcohol.getAllHydrogens(1));
      assertEquals(0,alcohol.getAtomCharge(1));
    }
  }

  @Test
  void idoRefresh() {
    var mol = parse("CO");
    DockingUtils.addImplicitHydrogens(mol);
    var grid = new MoleculeGrid(mol,.5,new Coordinates(10,10,10));
    var e = new IdoScore(new Molecule3D(),Set.of(),new int[0],grid);
    var p = new LigandPose(new Conformer(mol),e,0);
    var state = p.getState();
    assertEquals(7,state.length); // six rigid coordinates plus the hydroxyl torsion
    state[0]=1.25;
    p.setState(state);
    var cart = p.getCartState();
    assertEquals(18,cart.length);
    if (OLD_STATE) {
      if (AbstractForceField.class.desiredAssertionStatus())
        assertThrows(AssertionError.class,() -> e.updateState());
      else assertThrows(ArrayIndexOutOfBoundsException.class,() -> e.updateState());
    } else e.updateState();
    assertArrayEquals(cart,p.getCartState());
    assertEquals(0,e.getScore());
  }

  @Test
  void independentHistograms() throws Exception {
    // Instantiate an isolated table. No mutation of the public singleton.
    var ctor = InteractionDistanceStatistics.class.getDeclaredConstructor();
    ctor.setAccessible(true);
    var db = ctor.newInstance();
    assertNotSame(InteractionDistanceStatistics.getInstance(),db);
    var file = temp.resolve("pairs.txt");
    String pair = ((6L<<32)|8L)+" ";
    db.write(file.toString());
    assertTrue(Files.readAllLines(file).stream().noneMatch(line -> line.startsWith(pair)));
    for (int i=0;i<30;i++) {
      double center = .2*i;
      db.addInteraction(6,8,center+.09);
      if (i>0) db.addInteraction(8,6,center-.09);
    }
    db.addInteraction(6,8,5.92);
    db.addInteraction(6,8,6);
    db.readFromFile();
    db.readFromFile();
    db.write(file.toString());
    var rows = Files.readAllLines(file).stream().filter(line -> line.startsWith(pair)).toList();
    assertEquals(List.of(pair+"1"+" 2".repeat(29)),rows);
  }

  @Test
  void publicEntryPoints() {
    // These public default constructors carry no state.
    assertNotNull(new ScoringTask());
    assertNotNull(new InteractionAtomTypeCalculator());
    assertNotNull(new WaterInteractionHelper());
    var carbon = parse("C");
    int type = InteractionAtomTypeCalculator.getAtomType(carbon,0);
    assertEquals(6|(3<<7),type);
    assertEquals(0,ScoringTask.calcScore(carbon,type,new Coordinates(20,0,0),new int[]{type}));
    assertTrue(WaterInteractionHelper.qualifiesAsWaterNeighbour(8,2.73));
    assertFalse(WaterInteractionHelper.qualifiesAsWaterNeighbour(8,3.1));
    var error = new DockingFailedException("missing explicit hydrogens");
    assertEquals("missing explicit hydrogens",error.getMessage());
    assertNull(error.getCause());
    // AtomClassifier is abstract. Supply one flagged oxygen query.
    var classifier = new AtomClassifier() {
      {
        var oxygen = parse("O");
        oxygen.setFragment(true);
        oxygen.setName("oxygen");
        initialize(new StereoMolecule[]{oxygen},new int[][]{{0}});
      }
      public int getAtomTypeIndex(String name) { return "oxygen".equals(name) ? 8 : 0; }
      public String getAtomTypeName(int type) { return type==8 ? "oxygen" : "unknown"; }
    };
    assertArrayEquals(new int[]{0,0,8,8},classifier.classifyAtoms(parse("CC(=O)O")));
    assertArrayEquals(new int[]{0,0,0},classifier.classifyAtoms(parse("CCN")));
  }
}
