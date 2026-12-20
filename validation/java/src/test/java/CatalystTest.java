import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Canonizer;
import com.actelion.research.chem.reaction.Reaction;
import java.util.List;
import org.junit.jupiter.api.Test;

class CatalystTest {
  @Test
  void catalystChannels() {
    for (var absolute : new boolean[] {false, true}) {
      for (int mode = 0; mode < 32; mode++) {
        check(absolute, mode);
        check(absolute, mode, "[Pd]");
        check(absolute, mode, "[Pd]", "NCCN", "[Pd]");
        check(absolute, mode, "NCCN", "[Pd]", "c1ccncc1");
      }
    }
  }

  private static void check(boolean absolute, int mode, String... catalysts) {
    var reaction = new Reaction();
    reaction.addReactant(Runner.parse("CO"));
    reaction.addProduct(Runner.parse("C=O"));
    for (var smiles : catalysts) reaction.addCatalyst(Runner.parse(smiles));
    var text = encode(reaction, absolute, mode);
    var extracted = decodeCatalysts(text.getBytes(UTF_8));
    var complete = decode(text, true);
    var selected = decode(text, INCLUDE_ALL, null);
    int expected = (mode & INCLUDE_CATALYSTS) == 0 ? 0 : catalysts.length;
    assertEquals(0, decode(text, INCLUDE_DEFAULT, null).getCatalysts(), text);
    assertEquals(expected, complete.getCatalysts(), text);
    assertEquals(expected, selected.getCatalysts(), text);
    if (expected == 0) {
      assertNull(extracted, text);
      return;
    }
    assertEquals(expected, extracted.length, text);
    for (int i = 0; i < expected; i++) {
      var source = Runner.parse(catalysts[i]);
      for (var m : List.of(extracted[i], complete.getCatalyst(i), selected.getCatalyst(i))) {
        assertEquals(source.getAllAtoms(), m.getAllAtoms(), text);
        assertEquals(source.getAllBonds(), m.getAllBonds(), text);
        // The option-based decoder may leave multi-atom coordinates unset.
        assertEquals(source.getIDCode(), new Canonizer(m).getIDCode(), text);
      }
    }
  }

  @Test
  void copyEditAndRemove() {
    var r = new Reaction();
    r.addCatalyst(Runner.parse("[Pd]"));
    r.addCatalyst(Runner.parse("[Ni]"), 0);
    assertFalse(r.isEmpty());
    assertEquals(0, r.getMolecules());
    assertEquals(28, r.getCatalyst(0).getAtomicNo(0));
    assertEquals(46, r.getCatalyst(1).getAtomicNo(0));
    var copy = new Reaction(r);
    copy.getCatalyst(0).setAtomicNo(0, 78);
    assertEquals(28, r.getCatalyst(0).getAtomicNo(0), "source after platinum substitution");
    copy.removeCatalysts();
    assertTrue(copy.isEmpty());
    assertEquals(2, r.getCatalysts());
    r.addReactant(Runner.parse("CO"));
    r.addProduct(Runner.parse("C=O"));
    var without = new Reaction(r);
    without.removeCatalysts();
    assertEquals(2, without.getMolecules());
    assertEquals(encode(r, false, INCLUDE_DEFAULT), encode(without, false, INCLUDE_DEFAULT));
    assertNotEquals(encode(r, false, INCLUDE_ALL), encode(without, false, INCLUDE_ALL));
    assertSame(r, decode(encode(without, false, INCLUDE_ALL), true, r));
    assertEquals(0, r.getCatalysts());
    assertEquals(2, r.getMolecules());
  }

  @Test
  void catalystFields() {
    assertNull(decodeCatalysts(null));
    assertNull(decodeCatalysts(new byte[0]));
    var r = new Reaction();
    r.addReactant(Runner.parse("CO"));
    r.addProduct(Runner.parse("C=O"));
    for (var smiles : List.of("[15NH4+]", "[Cl-]", "[Pd]")) {
      r.addCatalyst(Runner.parse(smiles));
    }
    for (var absolute : new boolean[] {true, false}) {
      String[] f = encode(r, absolute);
      assertEquals(5, f.length);
      assertEquals(3, f[4].split("[+]", -1).length);
      for (var coords : new boolean[] {true, false}) {
        var strings = decode(f[0], null, null, null, f[4], coords, null);
        var bytes = decode(f[0].getBytes(UTF_8), null, null, null, f[4].getBytes(UTF_8), coords);
        for (var result : List.of(strings, bytes)) {
          assertEquals(3, result.getCatalysts());
          assertEquals(2, result.getMolecules());
          int[] elements = {7, 17, 46}, charges = {1, -1, 0}, masses = {15, 0, 0};
          for (int i = 0; i < 3; i++) {
            var m = result.getCatalyst(i);
            assertEquals(1, m.getAllAtoms());
            assertEquals(elements[i], m.getAtomicNo(0));
            assertEquals(charges[i], m.getAtomCharge(0));
            assertEquals(masses[i], m.getAtomMass(0));
          }
        }
      }
    }
  }
}
