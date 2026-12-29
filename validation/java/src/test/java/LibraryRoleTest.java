import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.ChemicalSpaceCreator;
import com.actelion.research.chem.chemicalspaces.synthon.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LibraryRoleTest {
  @TempDir Path dir;

  private static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(811);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static final String ETHYL = "CCBr.[Na+].[Cl-]";

  public static class Generator {
    public static void main(String[] args) throws Exception {
      boolean four = args[0].startsWith("4");
      var r = new Reaction("join");
      var templates =
          new ArrayList<>(
              List.of(
                  "[CH3:1]Br",
                  "[NH3:2]",
                  four ? "[CH2:3]([C:4](=[O:5])Cl)I" : "[CH3:3][C:4](=[O:5])Cl"));
      if (four) templates.add("[SH2:6]");
      if (args[0].endsWith("r")) Collections.reverse(templates);
      for (String query : templates) r.addReactant(mol(query));
      r.addProduct(mol("[CH3:1][NH:2][C:4](=[O:5])" + (four ? "[CH2:3][SH:6]" : "[CH3:3]")));
      r.setFragment(true);
      for (int i = 0; i < r.getMolecules(); i++)
        r.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
      var data = new HashMap<String, Map<String, List<String>>>();
      for (String s :
          List.of("CBr", ETHYL, "N", four ? "ICC(=O)Cl" : "CC(=O)Cl", "S", "NCCBr", "CCC"))
        data.put(mol(s).getIDCode(), Map.of("Code", List.of(s, "sample")));
      var space =
          new ChemicalSpaceCreator(data.keySet(), new ArrayList<>(List.of(r)), new File("."));
      space.setBBData(data);
      space.create();
    }
  }

  private Path generate(String mode) throws Exception {
    var cwd = Files.createDirectory(dir.resolve(mode));
    var paths = new LinkedHashSet<String>();
    for (Class<?> cls :
        List.of(
            Generator.class,
            org.junit.jupiter.api.Assertions.class,
            ChemicalSpaceCreator.class,
            SynthonCreator.class,
            StereoMolecule.class))
      paths.add(
          Path.of(cls.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    var log = cwd.resolve("run.log");
    var process =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-ea",
                "-Xmx192m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                String.join(File.pathSeparator, paths),
                Generator.class.getName(),
                mode)
            .directory(cwd.toFile())
            .redirectErrorStream(true)
            .redirectOutput(log.toFile())
            .start();
    try {
      assertTrue(process.waitFor(30, TimeUnit.SECONDS));
      var output = Files.readString(log);
      assertEquals(0, process.exitValue(), output);
      assertFalse(output.contains("Exception"), output);
      assertTrue(output.lines().toList().containsAll(List.of("totSize", "2")), output);
    } finally {
      process.destroyForcibly();
      assertTrue(process.waitFor(5, TimeUnit.SECONDS));
    }
    return cwd;
  }

  private static Map<String, StereoMolecule> role(
      Path dir, int index, Set<String> sources, Map<Integer, Integer> expectedMaps)
      throws Exception {
    var rxn = new Reaction();
    assertTrue(
        new RXNFileParser().parse(rxn, dir.resolve("join_" + index + ".rxn").toFile(), true));
    assertEquals(1, rxn.getReactants());
    assertEquals(1, rxn.getProducts());
    for (var m : List.of(rxn.getReactant(0), rxn.getProduct(0))) {
      var maps = new HashMap<Integer, Integer>();
      for (int a = 0; a < m.getAllAtoms(); a++) {
        int label = m.getAtomMapNo(a);
        if (label != 0) assertNull(maps.put(label, m.getAtomicNo(a)));
      }
      assertEquals(expectedMaps, maps);
    }
    char column = (char) ('A' + index);
    var result = new HashMap<String, StereoMolecule>();
    var table =
        new DWARFileParser(
            dir.resolve("CombinatorialLibraries/join/" + column + "/join.dwar").toFile());
    while (table.next()) {
      var label = table.getFieldData(table.getFieldIndex("Code"));
      var source = label.split(";")[0];
      assertEquals(source + ";sample;", label);
      assertEquals(
          mol(source).getIDCode(),
          table.getSpecialFieldData(table.getSpecialFieldIndex("Building Block")));
      var part =
          new IDCodeParser()
              .getCompactMolecule(table.getSpecialFieldData(table.getSpecialFieldIndex("Synthon")));
      assertNull(result.put(source, part));
    }
    assertEquals(sources, result.keySet());
    return result;
  }

  private static void checkConnectors(List<StereoMolecule> parts) {
    var pairs = new HashMap<Integer, List<Integer>>();
    for (int i = 0; i < parts.size(); i++) {
      var m = parts.get(i);
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      for (int a = 0; a < m.getAllAtoms(); a++) {
        int z = m.getAtomicNo(a);
        if (z < 92) {
          assertTrue(Set.of(6, 7, 8, 16).contains(z));
          continue;
        }
        assertEquals(1, m.getConnAtoms(a));
        assertEquals(1, m.getConnBondOrder(a, 0));
        pairs.computeIfAbsent(z, k -> new ArrayList<>()).add(i);
      }
    }
    assertEquals(parts.size() - 1, pairs.size());
    for (int i = 1; i < parts.size(); i++) assertTrue(pairs.containsValue(List.of(i - 1, i)));
  }

  // Traverse the independently expected acyclic graph starting at its only oxygen.
  private static String tree(StereoMolecule m, int atom, int parent, Set<Integer> seen) {
    assertTrue(seen.add(atom));
    assertEquals(0, m.getAtomCharge(atom));
    var branches = new ArrayList<String>();
    for (int i = 0; i < m.getConnAtoms(atom); i++) {
      int next = m.getConnAtom(atom, i);
      if (next != parent) branches.add(m.getConnBondOrder(atom, i) + tree(m, next, atom, seen));
    }
    Collections.sort(branches);
    return m.getAtomLabel(atom) + "(" + String.join(",", branches) + ")";
  }

  private static int assemble(List<StereoMolecule> parts, int start, String expected) {
    if (start == parts.size()) {
      var product = SynthonReactor.react(parts);
      assertNotNull(product);
      product.ensureHelperArrays(Molecule.cHelperNeighbours);
      var seen = new HashSet<Integer>();
      int oxygen = -1;
      for (int i = 0; i < product.getAllAtoms(); i++) if (product.getAtomicNo(i) == 8) oxygen = i;
      assertTrue(oxygen >= 0);
      assertEquals(expected, tree(product, oxygen, -1, seen));
      assertEquals(product.getAllAtoms(), seen.size());
      return 1;
    }
    int count = 0;
    for (int k = start; k < parts.size(); k++) {
      Collections.swap(parts, k, start);
      count += assemble(parts, start + 1, expected);
      Collections.swap(parts, k, start);
    }
    return count;
  }

  private static List<String> codes(List<StereoMolecule> parts) {
    return parts.stream().map(m -> new StereoMolecule(m).getIDCode()).toList();
  }

  private void library(boolean four) throws Exception {
    var acyl = four ? "ICC(=O)Cl" : "CC(=O)Cl";
    int n = four ? 4 : 3;
    for (boolean reversed : List.of(false, true)) {
      var cwd = generate(n + (reversed ? "r" : ""));
      var preview = new DWARFileParser(cwd.resolve("space.dwar").toFile());
      assertTrue(preview.getSpecialFieldIndex("Product") >= 0);
      assertFalse(preview.next());
      var alkyl = role(cwd, reversed ? n - 1 : 0, Set.of("CBr", ETHYL), Map.of(1, 6));
      var nitrogen = role(cwd, reversed ? n - 2 : 1, Set.of("N"), Map.of(2, 7)).get("N");
      var carbonyl =
          role(cwd, reversed ? n - 3 : 2, Set.of(acyl), Map.of(3, 6, 4, 6, 5, 8)).get(acyl);
      var sulfur = four ? role(cwd, reversed ? 0 : 3, Set.of("S"), Map.of(6, 16)).get("S") : null;
      for (String source : alkyl.keySet()) {
        var parts = new ArrayList<>(List.of(alkyl.get(source), nitrogen, carbonyl));
        if (four) parts.add(sulfur);
        checkConnectors(parts);
        var before = codes(parts);
        var side = four ? "1C(1S())" : "1C()";
        var tail = source.equals(ETHYL) ? "1C(1C())" : "1C()";
        assertEquals(four ? 24 : 6, assemble(parts, 0, "O(2C(" + side + ",1N(" + tail + ")))"));
        assertEquals(before, codes(parts));
      }
    }
  }

  @Test
  void threeComponentAmides() throws Exception {
    library(false);
  }

  @Test
  void fourComponentAmides() throws Exception {
    library(true);
  }
}
