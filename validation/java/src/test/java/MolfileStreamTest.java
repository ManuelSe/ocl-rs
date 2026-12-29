import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.*;
import java.lang.management.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MolfileStreamTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static StereoMolecule pair() {
    var mol = new StereoMolecule();
    mol.setName("pair");
    mol.addAtom(6);
    mol.addAtom(8);
    mol.setAtomMass(0, 13);
    mol.setAtomX(0, 1);
    mol.setAtomY(0, -2);
    mol.setAtomX(1, 3);
    mol.setAtomY(1, -2);
    mol.addBond(0, 1, Molecule.cBondTypeDouble);
    return mol;
  }

  private static void verifyPair(StereoMolecule m, double scale) {
    assertNotNull(m);
    assertEquals("pair", m.getName());
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(6, m.getAtomicNo(0));
    assertEquals(13, m.getAtomMass(0));
    assertEquals(8, m.getAtomicNo(1));
    assertEquals(2, m.getBondOrder(0));
    for (int i = 0; i < 2; i++) {
      assertEquals((1 + 2 * i) * scale, m.getAtomX(i), 1e-6);
      assertEquals(-2 * scale, m.getAtomY(i), 1e-6);
    }
  }

  private static long collections() {
    return ManagementFactory.getGarbageCollectorMXBeans().stream()
        .mapToLong(GarbageCollectorMXBean::getCollectionCount).sum();
  }

  private static boolean open(Path file) throws IOException {
    try (var entries = Files.list(Path.of("/proc/self/fd"))) {
      Path target = file.toRealPath();
      for (Path fd : entries.toList()) {
        try {
          if (Files.readSymbolicLink(fd).equals(target)) return true;
        } catch (NoSuchFileException closed) {
          // A different descriptor closed during iteration.
        }
      }
    }
    return false;
  }

  @Test
  void fileLifetime() throws Exception {
    var parser = new MolfileParser();
    var target = new StereoMolecule();
    int leaks = 0;
    boolean linux = Files.isDirectory(Path.of("/proc/self/fd"));
    for (String data : new String[] {
        new MolfileCreator(pair(), false).getMolfile(),
        new MolfileV3Creator(pair(), false).getMolfile(), "incomplete\n", ""}) {
      boolean valid = data.contains("M  END");
      for (int attempt = 0; ; attempt++) {
        assertTrue(attempt < 5, "no observation without garbage collection");
        Path file = Files.writeString(Files.createTempFile(dir, "pair", ".mol"), data);
        long before = collections();
        boolean ok = parser.parse(target, file.toFile());
        boolean retained = linux && open(file);
        assertEquals(valid, ok);
        if (valid) verifyPair(target, 1);
        if (before != collections()) continue;
        if (retained) leaks++;
        break;
      }
    }
    if (linux) assertEquals(PIN ? 4 : 0, leaks);
  }

  @Test
  void borrowedReadersAndCompactFiles() throws Exception {
    var p = new MolfileParser(MolfileParser.MODE_KEEP_HYDROGEN_MAP);
    var target = new StereoMolecule();
    for (boolean v3 : new boolean[] {true, false}) {
      String s = v3 ? new MolfileV3Creator(pair(), false).getMolfile()
                    : new MolfileCreator(pair(), false).getMolfile();
      for (boolean compact : new boolean[] {true, false}) {
        try (var in = new BufferedReader(new StringReader(s + "sentinel\n"))) {
          if (compact) verifyPair(p.getCompactMolecule(in), 1);
          else {
            assertTrue(p.parse(target, in));
            verifyPair(target, 1);
          }
          assertEquals("sentinel", in.readLine());
          assertEquals(v3, p.isV3000());
          assertArrayEquals(new int[] {0, 1}, p.getHandleHydrogenMap());
        }
      }
      Path file = Files.writeString(dir.resolve("pair.mol"), s);
      verifyPair(p.getCompactMolecule(file.toFile()), 1);
      if (Files.isDirectory(Path.of("/proc/self/fd"))) assertFalse(open(file));
      try (var in = new BufferedReader(new StringReader(""))) {
        assertFalse(p.parse(target, in));
        assertEquals(-1, in.read());
      }
    }
  }

  @Test
  void coordinateScaleAndWriters() throws Exception {
    for (double scale : new double[] {0.5, 1, 2}) {
      var mol = pair();
      var a = new StringBuilder();
      var b = new StringBuilder();
      var v2 = new MolfileCreator(mol, false, scale, a);
      var v3 = new MolfileV3Creator(mol, false, scale, b);
      assertEquals(scale, v3.getScalingFactor());
      var legacy = new StringWriter();
      var modern = new StringWriter();
      v2.writeMolfile(legacy);
      v3.writeMolfile(modern);
      assertEquals(a.toString(), legacy.toString());
      assertEquals(b.toString(), modern.toString());
      assertTrue(b.toString().contains(MolfileV3Creator.writeCTAB(mol, scale)));
      verifyPair(mol, 1);
      var parser = new MolfileParser();
      for (String text : new String[] {legacy.toString(), modern.toString()}) {
        var copy = new StereoMolecule();
        parser.setAssumeChiralTrue(true);
        assertTrue(parser.parse(copy, new StringBuffer(text)));
        assertTrue(parser.isChiralFlagSet());
        verifyPair(copy, scale);
      }
      var v2Default = new MolfileCreator(mol, false, new StringBuilder());
      var v3Default = new MolfileV3Creator(mol, false, new StringBuilder());
      assertEquals(1, v3Default.getScalingFactor());
      verifyPair(parser.getCompactMolecule(v2Default.getMolfile()), 1);
      verifyPair(parser.getCompactMolecule(v3Default.getMolfile()), 1);
    }
  }
}
