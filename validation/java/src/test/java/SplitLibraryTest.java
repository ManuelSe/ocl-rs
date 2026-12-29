import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.ChemicalSpaceCreator;
import com.actelion.research.chem.chemicalspaces.synthon.SynthonCreator;
import com.actelion.research.chem.io.DWARFileParser;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SplitLibraryTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(811);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static String source(boolean split, boolean acyl) {
    if (acyl) return split ? "[13CH3]C(=O)CC" : "[13CH3]C(=O)Cl";
    return split ? "O" : "CCO";
  }

  public static class Generator {
    public static void main(String[] args) {
      boolean split = Boolean.parseBoolean(args[0]);
      boolean reverse = Boolean.parseBoolean(args[1]);
      var r = new Reaction("ester");
      String acyl = "[13CH3:1][C:2](=[O:3])";
      String tail = "[CH2:4][CH3:5]";
      var first = mol(acyl + (split ? tail : "Cl"));
      var oxygen = mol(split ? "[OH2:6]" : "[OH:6]" + tail);
      oxygen.setAtomQueryFeature(0, Molecule.cAtomQFNoMoreNeighbours, true);
      r.addReactant(reverse ? oxygen : first);
      r.addReactant(reverse ? first : oxygen);
      r.addProduct(mol(acyl + "[O:6]" + tail));
      r.setFragment(true);
      for (int i = 0; i < 3; i++) r.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
      var data = new LinkedHashMap<String, Map<String, List<String>>>();
      var blocks = new ArrayList<>(List.of(source(split, true), source(split, false), "CO", "CCC"));
      if (reverse) Collections.reverse(blocks);
      for (var s : blocks) data.put(mol(s).getIDCode(), Map.of("Code", List.of(s)));
      var creator = new ChemicalSpaceCreator(Set.of(), new ArrayList<>(), new File("ignore"));
      creator.setOutdirectory(new File("."));
      creator.setReactions(new ArrayList<>(List.of(r)));
      creator.setBBs(data.keySet());
      creator.setBBData(data);
      creator.create();
    }
  }

  private Path generate(boolean split, boolean reverse) throws Exception {
    var cwd = Files.createDirectory(dir.resolve("ester-" + reverse));
    var paths = new LinkedHashSet<String>();
    // Load isolated class overlays before the base OCL JAR in a focused rerun.
    for (Class<?> cls :
        List.of(
            Generator.class,
            org.junit.jupiter.api.Assertions.class,
            ChemicalSpaceCreator.class,
            SynthonCreator.class,
            StereoMolecule.class)) {
      String path =
          Path.of(cls.getProtectionDomain().getCodeSource().getLocation().toURI()).toString();
      paths.remove(path);
      paths.add(path);
    }
    var log = cwd.resolve("run.log");
    var process =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-ea",
                "-Xmx192m",
                "-XX:ActiveProcessorCount=2",
                "-Djava.awt.headless=true",
                "-cp",
                String.join(File.pathSeparator, paths),
                Generator.class.getName(),
                Boolean.toString(split),
                Boolean.toString(reverse))
            .directory(cwd.toFile())
            .redirectErrorStream(true)
            .redirectOutput(log.toFile())
            .start();
    try {
      assertTrue(process.waitFor(15, TimeUnit.SECONDS));
      var output = Files.readString(log);
      assertEquals(0, process.exitValue(), output);
      assertFalse(output.contains("Exception"), output);
      assertTrue(output.lines().toList().containsAll(List.of("totSize", "1")), output);
    } finally {
      process.destroyForcibly();
      assertTrue(process.waitFor(5, TimeUnit.SECONDS));
    }
    assertFalse(Files.exists(cwd.resolve("ignore")));
    return cwd;
  }

  // Every atom in these small graphs has a distinct (element, isotope, degree) tuple.
  private static Set<String> edges(String id) {
    var m = new IDCodeParser().getCompactMolecule(id);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var names = new ArrayList<String>();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      assertEquals(0, m.getAtomCharge(i));
      assertTrue(m.getConnAtoms(i) > 0);
      var name =
          (m.getAtomMass(i) == 0 ? "" : m.getAtomMass(i)) + m.getAtomLabel(i) + m.getConnAtoms(i);
      assertFalse(names.contains(name), name);
      names.add(name);
    }
    var edges = new TreeSet<String>();
    for (int i = 0; i < m.getAllBonds(); i++) {
      var a = names.get(m.getBondAtom(0, i));
      var b = names.get(m.getBondAtom(1, i));
      int order = m.getBondOrder(i);
      assertTrue(order == 1 || order == 2);
      String bond = order == 1 ? "-" : "=";
      assertTrue(edges.add(a.compareTo(b) < 0 ? a + bond + b : b + bond + a));
    }
    return edges;
  }

  private static String code(DWARFileParser reader, String column) {
    return reader.getSpecialFieldData(reader.getSpecialFieldIndex(column));
  }

  private String preview(boolean split, boolean reverse) throws Exception {
    var cwd = generate(split, reverse);
    var preview = new DWARFileParser(cwd.resolve("space.dwar").toFile());
    assertTrue(preview.next());
    assertEquals("ester", preview.getFieldData(preview.getFieldIndex("Reaction1")));
    for (int i = 0; i < 2; i++) {
      boolean acyl = (i == 0) != reverse;
      String source = source(split, acyl);
      var role =
          new DWARFileParser(
              cwd.resolve("CombinatorialLibraries/ester/" + (i == 0 ? "A" : "B") + "/ester.dwar")
                  .toFile());
      assertTrue(role.next());
      assertEquals(source + ";", role.getFieldData(role.getFieldIndex("Code")));
      assertEquals(mol(source).getIDCode(), code(role, "Building Block"));
      assertEquals(code(role, "Building Block"), code(preview, "BB" + (i + 1)));
      var part = code(role, "Synthon");
      assertEquals(part, code(preview, "Synthon" + (i + 1)));
      var expected = new HashSet<String>();
      if (acyl) {
        if (!split || !PIN) expected.addAll(List.of("13C1-C3", "C3=O1", "C3-U1"));
        if (split) expected.addAll(List.of("C1-C2", "C2-Np1"));
      } else {
        expected.add("O2-U1");
        if (split) expected.add("Np1-O2");
        else expected.addAll(List.of("C1-C2", "C2-O2"));
      }
      assertEquals(expected, edges(part));
      assertFalse(role.next());
    }
    var product = code(preview, "Product");
    assertEquals(
        split && PIN
            ? Set.of("C1-C2", "C2-O2", "O2-U1")
            : Set.of("13C1-C3", "C3=O1", "C3-O2", "C2-O2", "C1-C2"),
        edges(product));
    assertFalse(preview.next());
    return product;
  }

  @Test
  void acylChloride() throws Exception {
    assertEquals(preview(false, false), preview(false, true));
  }

  @Test
  void oxygenInsertion() throws Exception {
    assertEquals(preview(true, false), preview(true, true));
  }
}
