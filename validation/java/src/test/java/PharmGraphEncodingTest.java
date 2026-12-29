import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.pharmacophoregraph.PharmGraphGenerator;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PharmGraphEncodingTest {
  private static final boolean PIN = true;
  private static final String[] MARKERS = {"[U]", "[Np]", "[Pu]", "[Am]"};

  private static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(17);
    return p.parseMolecule(s);
  }

  private static StereoMolecule graph(StereoMolecule m) {
    var g = new PharmGraphGenerator().generateDescriptor(m);
    g.ensureHelperArrays(cHelperNeighbours);
    return g;
  }

  private static void encoding(StereoMolecule g, int[] nodes, String... edges) {
    int[] actual = new int[g.getAllAtoms()];
    for (int i = 0; i < actual.length; i++) actual[i] = g.getAtomicNo(i);
    Arrays.sort(actual);
    assertArrayEquals(nodes, actual);
    List<String> seen = new ArrayList<>();
    for (int i = 0; i < g.getAllBonds(); i++) {
      int a = g.getAtomicNo(g.getBondAtom(0, i)), b = g.getAtomicNo(g.getBondAtom(1, i));
      String type =
          switch (g.getBondType(i)) {
            case cBondTypeMetalLigand -> "~";
            case cBondTypeSingle -> "-";
            case cBondTypeDouble -> "=";
            default -> throw new AssertionError();
          };
      seen.add(Math.min(a, b) + type + Math.max(a, b));
    }
    Collections.sort(seen);
    Arrays.sort(edges);
    assertEquals(List.of(edges), seen);
  }

  @Test
  void polarFeatures() {
    // Descriptor atoms encode roles. 80 is a polar centre, 85 and 110 are its acceptor and donor
    // labels.
    for (String s : List.of("CCO", "OCC", "CC(=O)N", "NC(C)=O"))
      encoding(graph(mol(s)), new int[] {71, 80, 85, 110}, "71-80", "80~85", "80~110");
    encoding(graph(mol("COC")), new int[] {71, 71, 80, 85}, "71-80", "71-80", "80~85");
    encoding(
        graph(mol("CC(=O)O")),
        new int[] {41, 71, 80, 85, 85, 110},
        "71-80",
        "80~85",
        "80~85",
        "80~110",
        "41~80");
    encoding(
        graph(mol("CCN")), new int[] {71, 78, 80, 85, 110}, "71-80", "78~80", "80~85", "80~110");
    var salt = mol("CCC.[Na+]");
    var g = graph(salt);
    assertEquals(3, salt.getAtoms());
    assertEquals(11, salt.getAllAtoms());
    assertNotSame(salt, g);
    encoding(g, new int[] {71, 71, 71}, "71-71", "71-71");
  }

  @Test
  void rings() {
    int[] sizes = {31, 32, 30, 36, 49, 50};
    for (int n = 3; n <= 8; n++) {
      int label = sizes[n - 3];
      var g = graph(mol("C1" + "C".repeat(n - 1) + "1"));
      encoding(
          g,
          new int[] {Math.min(label, 44), Math.max(label, 44)},
          Math.min(label, 44) + "~" + Math.max(label, 44));
    }
    encoding(graph(mol("n1ccccc1")), new int[] {36, 79, 85}, "36~79", "79~85");
    encoding(graph(mol("c1cccc2ccccc12")), new int[] {36, 36, 79, 79}, "36~79", "36~79", "79=79");
    encoding(
        graph(mol("c1ccccc1-c1ccccc1")), new int[] {36, 36, 79, 79}, "36~79", "36~79", "79-79");
    encoding(graph(mol("C1CC2CCC1C2")), new int[] {30, 30, 44, 44}, "30~44", "30~44", "44=44");
  }

  @Test
  void treeLinks() {
    for (int i = 0; i < 4; i++) {
      for (String end : List.of("C", "O", "N", "c1ccccc1")) {
        var m = mol(MARKERS[i] + end);
        assertEquals(92 + i, m.getAtomicNo(0));
        var tree = PharmacophoreTreeGenerator.generate(m);
        var links = tree.getNodes().stream().filter(PharmacophoreNode::isLinkNode).toList();
        assertEquals(1, links.size());
        assertEquals(i + 1, links.get(0).getFunctionalities()[0]);
      }
    }
  }

  private static void linkedCarbons() {
    for (int i = 0; i < 4; i++) {
      int label = 92 + i;
      for (String s : List.of("C" + MARKERS[i], MARKERS[i] + "C", MARKERS[i] + "c1ccccc1")) {
        var m = mol(s);
        m.ensureHelperArrays(cHelperCIP);
        if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> graph(m));
        else if (s.contains("c"))
          encoding(graph(m), new int[] {36, 79, label}, "36~79", "79-" + label);
        else encoding(graph(m), new int[] {71, label}, "71-" + label);
      }
    }
    var chain = mol("[U]CO[Np]");
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> graph(chain));
    else encoding(graph(chain), new int[] {71, 80, 85, 92, 93}, "71-92", "71-80", "80~85", "80-93");
  }

  private static void terminalPolar() {
    for (int i = 0; i < 4; i++) {
      int label = 92 + i;
      for (String s :
          List.of("O" + MARKERS[i], MARKERS[i] + "O", "N" + MARKERS[i], MARKERS[i] + "N")) {
        var g = graph(mol(s));
        if (PIN) encoding(g, new int[] {80, 85, 110}, "80~85", "80~110");
        else encoding(g, new int[] {80, 85, label, 110}, "80~85", "80~110", "80-" + label);
      }
    }
  }

  private static void macrocycles() {
    for (int n : new int[] {9, 10, 11, 12}) {
      var molecule = mol("C1" + "C".repeat(n - 2) + "O1");
      var ids = new HashSet<String>();
      for (int i = 0; i < n; i++) {
        var copy = new StereoMolecule(molecule);
        if (i != 0) copy.swapAtoms(i, 0);
        assertEquals(molecule.getIDCode(), copy.getIDCode());
        var g = graph(copy);
        ids.add(g.getIDCode());
        int single = 0, markers = 0;
        for (int b = 0; b < g.getBonds(); b++) {
          if (g.getBondType(b) == cBondTypeSingle) single++;
          if (g.getBondType(b) == cBondTypeMetalLigand) markers++;
        }
        assertEquals(1, markers);
        assertEquals(PIN ? n - 1 : n, single);
        assertEquals(n + 1, g.getAtoms());
      }
      if (PIN) assertTrue(ids.size() > 1);
      else assertEquals(1, ids.size());
    }
  }

  @Test
  void cyclicAndAcyclicControls() {
    // Eight-member rings are still condensed. Adamantane produces four mutually linked ring
    // centres.
    encoding(graph(mol("C1CCCCCCO1")), new int[] {44, 50, 85}, "44~50", "44~85");
    var cage = graph(mol("C1C2CC3CC1CC(C2)C3"));
    encoding(
        cage,
        new int[] {36, 36, 36, 36, 44, 44, 44, 44},
        "36~44",
        "36~44",
        "36~44",
        "36~44",
        "44=44",
        "44=44",
        "44=44",
        "44=44",
        "44=44",
        "44=44");
    var chain = graph(mol("CCCCOCCCC"));
    assertEquals(10, chain.getAtoms());
    assertEquals(9, chain.getBonds());
  }

  @Test
  void connectorsAndClosures() {
    assertAll(
        PharmGraphEncodingTest::linkedCarbons,
        PharmGraphEncodingTest::terminalPolar,
        PharmGraphEncodingTest::macrocycles);
  }
}
