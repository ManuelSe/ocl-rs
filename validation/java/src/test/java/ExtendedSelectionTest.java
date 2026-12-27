import static com.actelion.research.chem.ExtendedMoleculeFunctions.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class ExtendedSelectionTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    SmilesParser parser = new SmilesParser();
    parser.setRandomSeed(13);
    StereoMolecule m = parser.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule query(String s) {
    StereoMolecule q = mol(s);
    q.setFragment(true);
    q.ensureHelperArrays(cHelperCIP);
    return q;
  }

  @Test
  void componentsAndTies() {
    StereoMolecule single = mol("CCO");
    assertSame(single, getBiggestFragment(single));
    assertNull(getBiggestFragmentIDCode(null));
    assertEquals("", getBiggestFragmentIDCode(""));
    for (String input : List.of("CCO.[Na+]", "[Na+].CCO", "O.CCO.[Cl-]")) {
      StereoMolecule m = mol(input);
      String expected = single.getIDCode();
      assertEquals(expected, getBiggestFragmentIDCode(m.getIDCode()));
      StereoMolecule selected = getBiggestFragment(m);
      assertEquals(expected, selected.getIDCode());
      assertTrue(checkBiggestFragmentForUnwanted(m, List.of(11, 17)));
      assertFalse(checkBiggestFragmentForUnwanted(m, List.of(8)));
      selected.setAtomicNo(0, 7);
      assertEquals(expected, getBiggestFragment(m).getIDCode());
    }
    assertEquals(mol("CC").getIDCode(), getBiggestFragment(mol("CC.NO")).getIDCode());
    assertEquals(mol("NO").getIDCode(), getBiggestFragment(mol("NO.CC")).getIDCode());
  }

  @Test
  void tetrahedralSalts() {
    for (String s :
        List.of(
            "C[C@H](F)Cl",
            "C[C@@H](F)Cl",
            "F[C@@H](Cl)Br",
            "[13CH3][C@H](O)C(=O)[O-]",
            "C[C@H](O)[C@@H](O)CO")) {
      String expected = mol(s).getIDCode(), lost = mol(s.replace("@", "")).getIDCode();
      assertNotEquals(expected, lost);
      for (String salt : List.of(s + ".[Na+]", "[Na+]." + s, "O." + s + ".[Cl-]")) {
        StereoMolecule m = mol(salt);
        assertEquals(expected, getBiggestFragment(m).getIDCode());
        assertEquals(PIN ? lost : expected, getBiggestFragmentIDCode(m.getIDCode()), salt);
      }
    }
  }

  @Test
  void alkeneSalts() {
    String e = mol("C/C=C/C").getIDCode(), z = mol("C/C=C\\C").getIDCode();
    assertNotEquals(e, z);
    String unspecified = mol("CC=CC").getIDCode();
    assertNotEquals(e, unspecified);
    assertNotEquals(z, unspecified);
    assertEquals(PIN ? e : unspecified, getBiggestFragmentIDCode(mol("CC=CC.O").getIDCode()));
    assertEquals(e, getBiggestFragmentIDCode(mol("C/C=C/C.O").getIDCode()));
    assertEquals(PIN ? e : z, getBiggestFragmentIDCode(mol("C/C=C\\C.O").getIDCode()));
  }

  private static String withCoords(StereoMolecule m) {
    Canonizer c = new Canonizer(m);
    return c.getIDCode() + " " + c.getEncodedCoordinates(true);
  }

  @Test
  void suppliedCoordinates() {
    List<String> codes = new ArrayList<>();
    for (String s : List.of("C/C=C/C", "C/C=C\\C", "C[C@H](F)Cl", "C[C@@H](F)Cl")) {
      StereoMolecule one = mol(s);
      String code = withCoords(one);
      assertEquals(code, getBiggestFragmentIDCode(code));
      assertEquals(one.getIDCode(), getBiggestFragmentIDCode(one.getIDCode()));
      assertEquals(one.getIDCode(), getBiggestFragmentIDCode(withCoords(mol(s + ".[Na+]"))));
      codes.add(one.getIDCode());
    }
    // Preserve supplied 3D coordinates for both mirror images.
    Set<String> mirrorIds = new HashSet<>();
    for (int sign : new int[] {-1, 1}) {
      StereoMolecule m = mol("FC(Cl)(Br)I");
      m.getAtomCoordinates(1).set(0, 0, 0);
      m.getAtomCoordinates(0).set(sign, 1, 1);
      m.getAtomCoordinates(2).set(sign, -1, -1);
      m.getAtomCoordinates(3).set(-sign, 1, -1);
      m.getAtomCoordinates(4).set(-sign, -1, 1);
      m.invalidateHelperArrays(cHelperAll);
      String expected = new Canonizer(m).getIDCode();
      mirrorIds.add(expected);
      m.addMolecule(mol("[Na+]"));
      m.getAtomCoordinates(5).set(-5, -3, 2);
      assertEquals(expected, getBiggestFragmentIDCode(withCoords(m)));
    }
    assertEquals(2, mirrorIds.size());
    List<StereoMolecule> objects = parseIdCodes(codes);
    assertEquals(codes, objects.stream().map(StereoMolecule::getIDCode).toList());
  }

  @Test
  void inducedGraphAndCut() {
    StereoMolecule m = mol("CC(=O)NCC");
    for (int i = 0; i < m.getAtoms(); i++) m.setAtomMapNo(i, i + 1, false);
    String initial = m.getIDCode();
    StereoMolecule part = getFragment(m, new SubGraphIndices(new int[] {3, 1, 2, 4}));
    assertEquals(4, part.getAtoms());
    assertEquals(3, part.getBonds());
    Set<Integer> pairs = new HashSet<>();
    for (int b = 0; b < part.getBonds(); b++) {
      int x = part.getAtomMapNo(part.getBondAtom(0, b)),
          y = part.getAtomMapNo(part.getBondAtom(1, b));
      pairs.add(10 * Math.min(x, y) + Math.max(x, y));
      assertEquals(Math.min(x, y) == 2 && Math.max(x, y) == 3 ? 2 : 1, part.getBondOrder(b));
    }
    assertEquals(Set.of(23, 24, 45), pairs);
    assertEquals(initial, m.getIDCode());
    assertTrue(deleteBond(m, 3, 1));
    assertFalse(deleteBond(m, 1, 3));
    assertEquals(6, m.getAllAtoms());
    assertEquals(mol("CC=O.NCC").getIDCode(), m.getIDCode());
  }

  @Test
  void removeQueries() {
    StereoMolecule m = mol("CCCO");
    String id = m.getIDCode();
    StereoMolecule cc = query("CC"), co = query("CO");
    assertEquals(2, getNumSubstructure(m, cc.getIDCode()));
    assertThrows(RuntimeException.class, () -> removeSubstructureFromMolecule(m, cc));
    assertEquals(mol("CC").getIDCode(), removeSubstructureFromMolecule(m, co).getIDCode());
    assertEquals(id, removeSubstructureFromMolecule(m, query("N")).getIDCode());
    // The union of overlapping CC matches covers all three carbons.
    assertEquals(
        mol("O").getIDCode(), removeSubstructuresFromMolecule(m, List.of(cc, co)).getIDCode());
    assertEquals(0, removeSubstructuresFromMolecule(m, List.of(co, cc)).getAllAtoms());
    assertEquals(id, m.getIDCode());
    StereoMolecule any = mol("*CC(*)N");
    assertEquals(0, getNumWildcards(any));
    assertEquals(any.getIDCode(), removeWildcards(any).getIDCode());
    StereoMolecule wild = mol("FCC(F)N");
    wild.setAtomicNo(0, 0);
    wild.setAtomicNo(3, 0);
    assertEquals(2, getNumWildcards(wild));
    assertEquals(mol("CCN").getIDCode(), removeWildcards(wild).getIDCode());
    assertEquals(5, wild.getAllAtoms());
  }

  private static StereoMolecule withoutOxygen(boolean reversed) {
    StereoMolecule q = query(reversed ? "OC" : "CO");
    q.setAtomQueryFeature(reversed ? 0 : 1, cAtomQFExcludeGroup, true);
    q.ensureHelperArrays(cHelperRings);
    return q;
  }

  @Test
  void excludedSites() {
    for (boolean reversed : new boolean[] {false, true}) {
      StereoMolecule q = withoutOxygen(reversed);
      for (String s : List.of("CN", "NC", "CCO", "OCC")) {
        StereoMolecule m = mol(s);
        String original = m.getIDCode();
        SSSearcher ss = new SSSearcher();
        ss.setMol(q, m);
        assertEquals(1, ss.findFragmentInMolecule());
        int[] indices = ss.getMatchList().getFirst();
        assertEquals(-1, indices[reversed ? 0 : 1]);
        if (PIN) {
          assertThrows(
              ArrayIndexOutOfBoundsException.class, () -> removeSubstructureFromMolecule(m, q));
          assertThrows(
              ArrayIndexOutOfBoundsException.class,
              () -> removeSubstructuresFromMolecule(m, List.of(q)));
        } else {
          String expected = mol(s.contains("N") ? "N" : "CO").getIDCode();
          assertEquals(expected, removeSubstructureFromMolecule(m, q).getIDCode());
          assertEquals(expected, removeSubstructuresFromMolecule(m, List.of(q)).getIDCode());
        }
        assertEquals(original, m.getIDCode());
      }
    }
  }

  @Test
  void multipleExcludedMatches() {
    StereoMolecule q = withoutOxygen(false), m = mol("NCCN");
    assertEquals(2, getNumSubstructure(m, q.getIDCode()));
    assertEquals(
        "Fragment found more than once!",
        assertThrows(RuntimeException.class, () -> removeSubstructureFromMolecule(m, q))
            .getMessage());
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class,
          () -> removeSubstructuresFromMolecule(m, List.of(q)));
    else
      assertEquals(
          mol("N.N").getIDCode(), removeSubstructuresFromMolecule(m, List.of(q)).getIDCode());
    StereoMolecule absent = query("O");
    absent.setAtomQueryFeature(0, cAtomQFExcludeGroup, true);
    assertEquals(1, getNumSubstructure(m, absent.getIDCode()));
    if (PIN) {
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> removeSubstructureFromMolecule(m, absent));
      assertEquals("red:-1", getColorVectorSubstructure(m, absent, cAtomColorRed));
    } else {
      assertEquals(m.getIDCode(), removeSubstructureFromMolecule(m, absent).getIDCode());
      assertEquals(m.getIDCode(), removeSubstructuresFromMolecule(m, List.of(absent)).getIDCode());
      assertEquals("", getColorVectorSubstructure(m, absent, cAtomColorRed));
    }
    StereoMolecule protectedCarbon = mol("CO");
    assertEquals(
        protectedCarbon.getIDCode(),
        removeSubstructuresFromMolecule(protectedCarbon, List.of(q)).getIDCode());
  }

  @Test
  void excludedColors() {
    for (boolean reversed : new boolean[] {false, true}) {
      StereoMolecule m = mol("CN"), q = withoutOxygen(reversed);
      String vector = getColorVectorSubstructure(m, q, cAtomColorRed);
      if (PIN) assertEquals(Set.of("red:0", "red:-1"), Set.of(vector.split(";")));
      else assertEquals("red:0", vector);
      int[] match = reversed ? new int[] {-1, 0} : new int[] {0, -1};
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> setColorMCS2Molecule(m, q));
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> setColorMolecule(m, match));
      } else {
        setColorMCS2Molecule(m, q);
        assertEquals(cAtomColorBlue, m.getAtomColor(0));
        assertEquals(cAtomColorNone, m.getAtomColor(1));
        m.setAtomColor(1, cAtomColorOrange);
        setColorMolecule(m, match);
        assertEquals(cAtomColorBlue, m.getAtomColor(0));
        assertEquals(cAtomColorNone, m.getAtomColor(1));
      }
    }
  }

  @Test
  void colorControls() {
    int[] codes = {
      cAtomColorNone,
      cAtomColorBlue,
      cAtomColorRed,
      cAtomColorGreen,
      cAtomColorMagenta,
      cAtomColorOrange,
      cAtomColorDarkGreen,
      cAtomColorDarkRed
    };
    String[] names = {"black", "blue", "red", "green", "magenta", "orange", "darkGreen", "darkRed"};
    StereoMolecule m = mol("CCO");
    for (int i = 0; i < codes.length; i++) {
      m.setAtomColor(1, codes[i]);
      assertEquals(names[i], getcAtomColor2String(codes[i]));
      assertEquals(names[i], getColorVal2String(m, 1));
      assertEquals(names[i] + ":2;" + names[i] + ":0", getColorRecord(m, List.of(2, 0), codes[i]));
    }
    setColorMolecule(m, new int[] {0});
    setColorMoleculeFromBondIndex(m, new int[] {m.getBond(1, 2)}, cAtomColorRed);
    assertEquals(cAtomColorBlue, m.getAtomColor(0));
    assertEquals(cAtomColorRed, m.getAtomColor(1));
    assertEquals(cAtomColorRed, m.getAtomColor(2));
    setColorMCS2Molecule(m, query("CO"));
    assertEquals(cAtomColorNone, m.getAtomColor(0));
    assertEquals(cAtomColorBlue, m.getAtomColor(1));
    assertEquals(cAtomColorBlue, m.getAtomColor(2));
    StereoMolecule miss = query("N");
    assertEquals("", getColorVectorSubstructure(m, miss, cAtomColorRed));
    setColorMCS2Molecule(m, miss);
    for (int i = 0; i < 3; i++) assertEquals(cAtomColorNone, m.getAtomColor(i));
  }

  @Test
  void bridgeLengths() {
    // The editor encodes intervening atoms. A path with k interior carbons has k+1 bonds.
    StereoMolecule[] targets = new StereoMolecule[32];
    for (int n = 0; n < targets.length; n++) targets[n] = mol("F" + "C".repeat(n) + "Br");
    SSSearcher ss = new SSSearcher();
    for (int min = 0; min < 16; min++)
      for (int span = 0; span < 16; span++) {
        StereoMolecule q = query("FBr");
        q.setBondQueryFeature(0, cBondQFRing, true);
        setAtomBridge(q, 0, min, span);
        assertEquals(min, q.getBondBridgeMinSize(0));
        assertEquals(min + span, q.getBondBridgeMaxSize(0));
        assertEquals(0, q.getBondQueryFeatures(0) & ~cBondQFBridge);
        ss.setFragment(q);
        for (int n = 0; n < targets.length; n++) {
          ss.setMolecule(targets[n]);
          assertEquals(n >= min && n <= min + span, ss.isFragmentInMolecule());
        }
      }
  }

  private static String report(StereoMolecule m) {
    PrintStream saved = System.out;
    ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    try (PrintStream capture = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
      System.setOut(capture);
      analyzeMolecule(m);
    } finally {
      System.setOut(saved);
    }
    return bytes.toString(StandardCharsets.UTF_8);
  }

  @Test
  @ResourceLock(Resources.SYSTEM_OUT)
  void simpleNeighborLabels() {
    for (String s : List.of("CN", "CO", "CF", "CS", "CP", "CCl", "CBr", "CI")) {
      boolean small = List.of("CN", "CO", "CF").contains(s);
      String row =
          report(mol(s)).lines().filter(line -> line.startsWith("0\t")).findFirst().orElseThrow();
      int code = small ? 5 : 9;
      // Carbon code 2, single bond in bit 4 of the first neighbor block at bit 15.
      long type = 2L | ((16L | code) << 15);
      assertTrue(row.startsWith("0\t6\t" + type + "\tCarbon:"), row);
      String label =
          PIN ? (small ? "Fluor" : "Chlorine") : (small ? "Small Hetero" : "Large Hetero");
      assertTrue(row.contains("{" + label + ":"), row);
    }
  }

  @Test
  @ResourceLock(Resources.SYSTEM_OUT)
  void analysisControls() {
    String data = report(mol("NCC(=O)O"));
    assertTrue(data.contains("Acidic oxygen 4"));
    assertTrue(data.contains("Basic nitrogen 0"));
    assertEquals(5, data.lines().filter(line -> line.matches("[0-9]+\\t.*")).count());
    assertTrue(report(mol("CC")).contains("-{Carbon:"));
  }
}
