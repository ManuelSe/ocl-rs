import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class RingStateTest {
  @Test
  void cycleClosureAndOpening() {
    // Every vertex and edge in a simple cycle is in exactly one shortest cycle of size n.
    for (int n = 3; n <= 24; n++) {
      var m = Runner.parse("C".repeat(n));
      String path = m.getIDCode();
      m.addBond(n - 1, 0, cBondTypeSingle);
      m.ensureHelperArrays(cHelperRings);
      assertEquals(n, m.getBonds());
      for (int i = 0; i < n; i++) {
        assertEquals(n, m.getAtomRingSize(i));
        assertEquals(n, m.getBondRingSize(i));
        assertTrue(m.isRingAtom(i));
        assertTrue(m.isRingBond(i));
        assertFalse(m.isAromaticAtom(i));
        assertFalse(m.isAromaticBond(i));
      }
      assertEquals(Runner.parse("C1" + "C".repeat(n - 1) + "1").getIDCode(), m.getIDCode());
      m.deleteBond(n / 2);
      m.ensureHelperArrays(cHelperRings);
      for (int i = 0; i < n; i++) assertFalse(m.isRingAtom(i));
      assertEquals(path, m.getIDCode());
    }
  }

  @Test
  void aromaticityAfterReduction() {
    var m = Runner.parse("c1ccccc1");
    String old = m.getIDCode();
    int b = 0;
    while (m.getBondOrder(b) != 2) b++;
    m.setBondType(b, cBondTypeSingle);
    m.ensureHelperArrays(cHelperRings);
    for (int i = 0; i < 6; i++) {
      assertEquals(6, m.getBondRingSize(i));
      assertFalse(m.isAromaticBond(i));
      assertFalse(m.isAromaticAtom(i));
    }
    assertEquals(Runner.parse("C1=CC=CCC1").getIDCode(), m.getIDCode());
    m.setBondType(b, cBondTypeDouble);
    assertEquals(old, m.getIDCode());
    for (int i = 0; i < 6; i++) assertTrue(m.isAromaticBond(i));
  }

  @Test
  void parserBoundaryAndReuse() {
    var p = new SmilesParser(SmilesParser.MODE_NO_STACKTRACES);
    assertNull(p.parseMolecule((String) null));
    // Characterize permissive end-of-input for unclosed branches separately from malformed rings.
    for (int n = 1; n <= 32; n++) {
      String chain = "C".repeat(n);
      assertNull(p.parseMolecule(chain + "1"));
      assertNull(p.parseMolecule(chain + ")"));
      assertEquals(Runner.parse(chain).getIDCode(), p.parseMolecule(chain + "(").getIDCode());
      assertEquals(n, p.parseMolecule(chain).getAllAtoms());
    }
  }

  @Test
  void independentConcurrentIdentities() throws Exception {
    String[] inputs = {"N[C@@H](F)Cl", "N[C@H](F)Cl", "c1ccccc1", "[2H]O", "[Cl-].[Na+]"};
    String[] expected =
        java.util.Arrays.stream(inputs)
            .map(s -> Runner.parse(s).getIDCode())
            .toArray(String[]::new);
    try (var pool = Executors.newFixedThreadPool(4)) {
      var results = new java.util.ArrayList<Future<String>>();
      for (int i = 0; i < 100; i++) {
        String s = inputs[i % inputs.length];
        results.add(pool.submit(() -> Runner.parse(s).getIDCode()));
      }
      for (int i = 0; i < results.size(); i++)
        assertEquals(expected[i % inputs.length], results.get(i).get(10, TimeUnit.SECONDS));
    }
  }
}
