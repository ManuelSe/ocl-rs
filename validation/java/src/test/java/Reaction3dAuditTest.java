import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import org.junit.jupiter.api.Test;

class Reaction3dAuditTest {
  private static StereoMolecule tetra() {
    var m = new StereoMolecule();
    int center = m.addAtom(6);
    int[] elements = {53, 35, 17, 9};
    for (int i = 0; i < elements.length; i++) {
      int a = m.addAtom(elements[i]);
      m.addBond(center, a, 1);
      m.setAtomX(a, i < 2 ? 1 : -1);
      m.setAtomY(a, i % 2 == 0 ? 1 : -1);
      m.setAtomZ(a, i == 0 || i == 3 ? 1 : -1);
    }
    return m;
  }

  private static Reaction fixture(StereoMolecule reactant) {
    var r = new Reaction();
    var p = new SmilesParser();
    r.addReactant(reactant);
    r.addProduct(p.parseMolecule("C=O"));
    r.addCatalyst(p.parseMolecule("[Pd]"));
    return r;
  }

  private static void palladium(Reaction r) {
    assertEquals(1, r.getCatalysts());
    assertEquals(46, r.getCatalyst(0).getAtomicNo(0));
  }

  @Test
  void coordinatePrefix() {
    var r = fixture(tetra());
    for (boolean absolute : new boolean[] {false, true}) {
      String[] f = encode(r, absolute);
      assertTrue(f[2].startsWith(absolute ? "#q" : "#a"));
      var strings = decode(f[0], f[1], f[2], null, f[4], false, null);
      var bytes =
          decode(
              f[0].getBytes(UTF_8), null, f[2].getBytes(UTF_8), null, f[4].getBytes(UTF_8), false);
      for (var separate : new Reaction[] {strings, bytes}) {
        assertTrue(separate.getReactant(0).is3D());
        palladium(separate);
      }
      String coords = encode(r, absolute, INCLUDE_COORDS);
      String all = encode(r, absolute, INCLUDE_ALL);
      // reaction-005. The coordinate prefix is consumed as the drawing-object separator.
      assertFalse(decode(coords, false).getReactant(0).is3D());
      assertFalse(decode(coords, INCLUDE_COORDS, null).getReactant(0).is3D());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> decode(all, false));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> decode(all, INCLUDE_ALL, null));
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> decodeCatalysts(all.getBytes(UTF_8)));
    }
  }

  @Test
  void emptyAndOmitted() {
    var zero = new StereoMolecule();
    zero.addBond(zero.addAtom(6), zero.addAtom(8), 1);
    for (var first :
        new StereoMolecule[] {
          new StereoMolecule(), zero, new SmilesParser().parseMolecule("CO"), tetra()
        }) {
      var r = fixture(first);
      for (int mode :
          new int[] {
            INCLUDE_CATALYSTS, INCLUDE_DRAWING_OBJECTS, INCLUDE_MAPPING, INCLUDE_RXN_CODE_ONLY
          }) {
        String text = encode(r, true, mode);
        if (mode == INCLUDE_CATALYSTS) {
          palladium(decode(text, false));
          palladium(decode(text, INCLUDE_ALL, null));
          assertEquals(46, decodeCatalysts(text.getBytes(UTF_8))[0].getAtomicNo(0));
        } else {
          assertEquals(0, decode(text, false).getCatalysts());
          assertNull(decodeCatalysts(text.getBytes(UTF_8)));
        }
      }
    }
  }
}
