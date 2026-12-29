import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorEncoder;
import com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.CreatorMolDistHistViz;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexophoreDensityTest {
  private static final boolean PIN = true;

  private static MolDistHist graph(int count) {
    var graph = new MolDistHist(count);
    for (int i = 0; i < count; i++) {
      var node = new PPNode();
      node.add(6 + i);
      node.realize();
      graph.addNode(node);
    }
    graph.realize();
    return graph;
  }

  // Exactly 100 observations. Step 17 visits all 80 bins before repeating.
  private static byte[] histogram(int n, boolean spread) {
    var h = new byte[80];
    for (int i = 0; i < n; i++) h[spread ? (17 * i + 79) % 80 : i] = 1;
    h[spread ? 79 : 0] += 100 - n;
    return h;
  }

  private static void edges(int occupancy, boolean spread) {
    var codec = new DistHistEncoder();
    var compact = MolDistHistEncoder.getInstance();
    for (int focus = 0; focus < 3; focus++) {
      var original = graph(3);
      byte[][] bins = {histogram(1, false), histogram(2, true), histogram(3, false)};
      bins[focus] = histogram(occupancy, spread);
      original.setDistHist(0, 1, bins[0]);
      original.setDistHist(0, 2, bins[1]);
      original.setDistHist(1, 2, bins[2]);
      var restored = graph(3);
      DistHistEncoder.getInstance().decodeHistograms(codec.encodeHistograms(original), restored);
      var text = compact.encode(original);
      var round = compact.decode(text);
      for (var g : List.of(restored, round)) {
        assertArrayEquals(bins[0], g.getDistHist(0, 1));
        assertArrayEquals(bins[1], g.getDistHist(2, 0));
        assertArrayEquals(bins[2], g.getDistHist(1, 2));
      }
      assertEquals(text, compact.encode(round));
    }
  }

  @Test
  void sparse() {
    for (int n = 1; n < 64; n++) for (boolean spread : List.of(false, true)) edges(n, spread);
    assertEquals("", new DistHistEncoder().encodeHistograms(graph(1)));
    for (int bin = 0; bin < 80; bin++) {
      var g = graph(2);
      var h = new byte[80];
      h[bin] = 100;
      g.setDistHist(0, 1, h);
      // Six count bits, seven position bits, six run bits, eight weight bits.
      int word = 1 | (bin << 6) | (1 << 13) | (100 << 19);
      assertArrayEquals(
          new int[] {word},
          new DescriptorEncoder().decode(DistHistEncoder.getInstance().encodeHistograms(g)));
    }
  }

  @Test
  void nodePayload() {
    var g = graph(3);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) g.setDistHist(i, j, histogram(1, false));
    var codec = MolDistHistEncoder.getInstance();
    var encoded = codec.encode(g);
    // One type, its three little-endian bytes and frequency, padded to a whole word.
    assertArrayEquals(
        new byte[] {1, 6, 0, 0, 1, 1, 7, 0, 0, 1, 1, 8, 0, 0, 1, 0},
        MolDistHistEncoder.decodeNodes(encoded.split(" ")[0]));
    assertEquals(3, codec.decode(encoded).getNumPPNodes());
  }

  // disthist-004
  @Test
  void dense() {
    assertAll(FlexophoreDensityTest::sixtyFour, FlexophoreDensityTest::placeholder);
    if (!PIN)
      for (int n = 64; n <= 80; n++) for (boolean spread : List.of(false, true)) edges(n, spread);
  }

  private static void sixtyFour() {
    var codec = MolDistHistEncoder.getInstance();
    var g = graph(2);
    byte[] h = histogram(64, false);
    g.setDistHist(0, 1, h);
    var round = codec.decode(codec.encode(g));
    assertArrayEquals(PIN ? new byte[80] : h, round.getDistHist(0, 1));
    if (!PIN) {
      // The extension marker and first 63-bin run fill the low 32 bits exactly.
      var words = new DescriptorEncoder().decode(DistHistEncoder.getInstance().encodeHistograms(g));
      assertEquals(63 | (127 << 6) | (1 << 13) | (63 << 26), words[words.length - 1]);
    }
  }

  private static void placeholder() {
    var codec = MolDistHistEncoder.getInstance();
    var m = new Molecule3D(new SmilesParser().parseMolecule("NCCO"));
    m.ensureHelperArrays(Molecule.cHelperRings);
    var placeholder = new CreatorMolDistHistViz().createWithoutCoordinates(m).getMolDistHist();
    var ones = new byte[80];
    Arrays.fill(ones, (byte) 1);
    assertArrayEquals(ones, placeholder.getDistHist(0, 1));
    var text = codec.encode(placeholder);
    var handler = DescriptorHandlerFlexophore.getDefaultInstance();
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> codec.decode(text));
      assertSame(DescriptorHandlerFlexophore.FAILED_OBJECT, handler.decode(text));
    } else {
      assertArrayEquals(ones, codec.decode(text).getDistHist(0, 1));
      assertArrayEquals(ones, handler.decode(text).getDistHist(0, 1));
    }
  }
}
