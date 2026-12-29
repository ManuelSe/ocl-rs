import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.ChemicalSpaceCreator;
import com.actelion.research.chem.chemicalspaces.synthon.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChemicalSpaceTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static StereoMolecule mol(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(811);
    var m = p.parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static Reaction template(Reaction r, String first, String second, String product) {
    r.addReactant(mol(first));
    if (second != null) r.addReactant(mol(second));
    r.addProduct(mol(product));
    r.setFragment(true);
    for (int i = 0; i < r.getMolecules(); i++)
      r.getMolecule(i).ensureHelperArrays(Molecule.cHelperCIP);
    return r;
  }

  private static Reaction coupling(Reaction r, boolean symmetric) {
    return template(
        r,
        "[CH3:1]Br",
        symmetric ? "[CH3:2]Br" : "[NH3:2]",
        symmetric ? "[CH3:1][CH3:2]" : "[CH3:1][NH2:2]");
  }

  @Test
  void exclusiveRoles() {
    var fp = new DescriptorHandlerLongFFP512();
    for (boolean same : List.of(false, true)) {
      var r = coupling(new Reaction(), same);
      var search = new SSSearcherWithIndex[2];
      for (int i = 0; i < 2; i++) {
        search[i] = new SSSearcherWithIndex();
        var query = r.getReactant(i);
        search[i].setFragment(query, fp.createDescriptor(query));
      }
      for (String s : List.of("CCBr", "CCN", "NCCBr", "CCC", "CCBr")) {
        var m = mol(s);
        var before = m.getIDCode();
        for (int role = 0; role < 2; role++) {
          boolean expected = same ? s.endsWith("Br") : s.equals(role == 0 ? "CCBr" : "CCN");
          assertEquals(
              expected,
              ChemicalSpaceCreator.matchesReactionRole(r, search, role, m, fp.createDescriptor(m)),
              s);
          assertEquals(
              expected, ChemicalSpaceCreator.matchesReactionRole(r, search, role, m, null), s);
        }
        assertEquals(before, new StereoMolecule(m).getIDCode());
      }
    }
  }

  private static Set<Integer> labels(StereoMolecule m) {
    var seen = new HashSet<Integer>();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      int n = m.getAtomMapNo(i);
      if (n != 0) assertTrue(seen.add(n));
    }
    return seen;
  }

  private static List<Integer> connectors(StereoMolecule m) {
    var result = new ArrayList<Integer>();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    for (int i = 0; i < m.getAtoms(); i++) {
      if (m.getAtomicNo(i) >= 92) {
        assertEquals(1, m.getConnAtoms(i));
        assertEquals(0, m.getAtomMapNo(i));
        result.add(m.getAtomicNo(i));
      }
    }
    Collections.sort(result);
    return result;
  }

  @Test
  void substitution() throws Exception {
    var r = coupling(new Reaction(dir.resolve("simple").toString()), false);
    var parts = SynthonCreator.create(r);
    assertEquals(2, parts.length);
    var fragments = new ArrayList<StereoMolecule>();
    for (int i = 0; i < 2; i++) {
      var piece = parts[i].getProduct(0);
      assertEquals(Set.of(i + 1), labels(piece));
      assertEquals(List.of(92), connectors(piece));
      assertEquals(2, piece.getAtoms());
      assertEquals(i + 6, piece.getAtomicNo(0));
      assertEquals(1, piece.getBondOrder(0));
      fragments.add(piece);
    }
    var product = SynthonReactor.react(fragments);
    assertEquals(2, product.getAllAtoms());
    assertEquals(1, product.getAllBonds());
    assertEquals(1, product.getBondOrder(0));
    assertEquals(13, product.getAtomicNo(0) + product.getAtomicNo(1));
    assertTrue(connectors(product).isEmpty());
    r.addProduct(mol("O"));
    var error = assertThrows(Exception.class, () -> SynthonCreator.create(r));
    assertEquals("only reactions with one product are supported", error.getMessage());
  }

  @Test
  void ringOwnership() throws Exception {
    var r =
        template(
            new Reaction(dir.resolve("ring").toString()),
            "[CH2:1]1[CH2:2]O1",
            "[NH3:3]",
            "[CH:1]1([NH2:3])[CH2:2]O1");
    var ring = SynthonCreator.create(r)[0].getProduct(0);
    assertEquals(List.of(92), connectors(ring));
    assertEquals(Set.of(1, 2), labels(ring));
    assertEquals(4, ring.getAllAtoms());
    assertEquals(1, ring.getRingSet().getSize());
    assertEquals(3, ring.getRingSet().getRingSize(0));
  }

  @Test
  void roleContributions() throws Exception {
    var r =
        template(
            new Reaction(dir.resolve("insert").toString()),
            "[CH3:1][C:2](=[O:3])[CH3:4]",
            "[OH2:5]",
            "[CH3:1][C:2](=[O:3])[O:5][CH3:4]");
    var parts = SynthonCreator.create(r);
    var left = parts[0].getProduct(0);
    var inserted = parts[1].getProduct(0);
    var stored =
        new RXNFileParser().getReaction(dir.resolve("insert_0.rxn").toFile(), true).getProduct(0);
    for (var m : List.of(left, stored)) {
      assertEquals(PIN ? Set.of(4) : Set.of(1, 2, 3, 4), labels(m));
      assertEquals(PIN ? List.of(93) : List.of(92, 93), connectors(m));
    }
    assertEquals(Set.of(5), labels(inserted));
    assertEquals(List.of(92, 93), connectors(inserted));
    var result = SynthonReactor.react(List.of(left, inserted));
    assertEquals(PIN ? 3 : 5, result.getAllAtoms());
    assertEquals(PIN ? List.of(92) : List.of(), connectors(result));
    if (!PIN) {
      assertEquals(4, result.getAllBonds());
      assertEquals(Set.of(1, 2, 3, 4, 5), labels(result));
      var index = new int[6];
      for (int a = 0; a < 5; a++) index[result.getAtomMapNo(a)] = a;
      for (int[] edge : new int[][] {{1, 2, 1}, {2, 3, 2}, {2, 5, 1}, {5, 4, 1}}) {
        assertEquals(edge[2], result.getBondOrder(result.getBond(index[edge[0]], index[edge[1]])));
      }
    }
    for (boolean prepared : List.of(false, true)) {
      var raw = new Reaction(dir.resolve("raw").toString());
      for (int i = 1; i <= 2; i++) {
        var m = new StereoMolecule();
        m.setAtomMapNo(m.addAtom(5 + i), i, false);
        if (prepared) m.ensureHelperArrays(Molecule.cHelperNeighbours);
        raw.addReactant(m);
      }
      raw.addProduct(mol("[CH3:1][NH2:2]"));
      if (PIN && !prepared)
        assertThrows(NullPointerException.class, () -> SynthonCreator.create(raw));
      else {
        var made = SynthonCreator.create(raw);
        for (int i = 0; i < 2; i++) assertEquals(Set.of(i + 1), labels(made[i].getProduct(0)));
      }
    }
  }

  // Keep both space.dwar and the per-role RXN files in the child working directory.
  public static class Generator {
    static class DrawLimit extends Error {}

    static class Counted extends Reaction {
      int draws;

      Counted() {
        super("join");
      }

      @Override
      public String getName() {
        if (StackWalker.getInstance()
                .walk(
                    frames ->
                        frames.anyMatch(f -> f.getMethodName().equals("generateRandomProducts")))
            && ++draws > 64) throw new DrawLimit();
        return super.getName();
      }
    }

    public static void main(String[] args) {
      String option = args[0];
      boolean symmetric = option.equals("symmetric");
      var join = coupling(symmetric ? new Counted() : new Reaction("join"), symmetric);
      var step = template(new Reaction("exchange"), "[CH3:1]Cl", null, "[CH3:1]Br");
      var input = new ArrayList<>(List.of(join));
      if (option.equals("constructor") || option.equals("removed")) input.add(step);
      var space = new ChemicalSpaceCreator(Set.of(), input, new File("unused"));
      if (option.equals("setter")) space.setReactions(new ArrayList<>(List.of(join, step)));
      if (option.equals("removed")) space.setReactions(new ArrayList<>(List.of(join)));
      var first = mol(symmetric ? "CBr" : "CCl").getIDCode();
      var other = mol(symmetric ? "CCBr" : "N").getIDCode();
      space.setBBs(Set.of(first, other));
      space.setBBData(
          Map.of(first, Map.of("Code", List.of("one")), other, Map.of("Code", List.of("two"))));
      space.setOutdirectory(new File("."));
      try {
        space.create();
      } catch (DrawLimit exhausted) {
        System.out.println("draw limit reached");
      }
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
      assertEquals(PIN && mode.equals("symmetric"), output.contains("draw limit reached"), output);
    } finally {
      process.destroyForcibly();
    }
    return cwd;
  }

  private static Set<String> products(Path cwd) {
    var reader = new DWARFileParser(cwd.resolve("space.dwar").toFile());
    int column = reader.getSpecialFieldIndex("Product");
    var result = new HashSet<String>();
    while (reader.next()) {
      var m = new IDCodeParser().getCompactMolecule(reader.getSpecialFieldData(column));
      assertEquals(m.getAllAtoms() - 1, m.getAllBonds());
      for (int b = 0; b < m.getAllBonds(); b++) assertEquals(1, m.getBondOrder(b));
      var atoms = new ArrayList<Integer>();
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      for (int a = 0; a < m.getAllAtoms(); a++) {
        atoms.add(m.getAtomicNo(a));
        assertEquals(0, m.getAtomCharge(a));
        assertTrue(m.getConnAtoms(a) >= 1 && m.getConnAtoms(a) <= 2);
        if (m.getAtomicNo(a) == 7) assertEquals(m.getAllAtoms() - 1, m.getConnAtoms(a));
      }
      Collections.sort(atoms);
      assertTrue(result.add(atoms.toString()));
      assertEquals("join", reader.getFieldData(reader.getFieldIndex("Reaction1")));
    }
    return result;
  }

  private static void role(Path cwd, String role, String label, String source) {
    var file = cwd.resolve("CombinatorialLibraries/join/" + role + "/join.dwar");
    assertTrue(Files.exists(file));
    var table = new DWARFileParser(file.toFile());
    assertTrue(table.next());
    assertEquals(label + ";", table.getFieldData(table.getFieldIndex("Code")));
    assertEquals(
        mol(source).getIDCode(),
        table.getSpecialFieldData(table.getSpecialFieldIndex("Building Block")));
    assertFalse(table.next());
  }

  @Test
  void initialFunctionalization() throws Exception {
    var cwd = generate("constructor");
    assertEquals(Set.of("[6, 7]", "[6, 6, 7]"), products(cwd));
    role(cwd, "A", "one", "CCl");
    role(cwd, "B", "two", "N");
  }

  @Test
  void reactionSelection() throws Exception {
    var viaSetter = generate("setter");
    var removed = generate("removed");
    var symmetric = generate("symmetric");
    var both = Set.of("[6, 7]", "[6, 6, 7]");
    assertEquals(PIN ? Set.of() : both, products(viaSetter));
    assertEquals(PIN ? both : Set.of(), products(removed));
    var missing = PIN ? viaSetter : removed;
    role(missing, PIN ? "A" : "B", "two", "N");
    assertFalse(
        Files.exists(
            missing.resolve("CombinatorialLibraries/join/" + (PIN ? "B" : "A") + "/join.dwar")));
    if (PIN) assertFalse(Files.exists(symmetric.resolve("space.dwar")));
    else assertEquals(Set.of("[6, 6]", "[6, 6, 6]", "[6, 6, 6, 6]"), products(symmetric));
  }
}
