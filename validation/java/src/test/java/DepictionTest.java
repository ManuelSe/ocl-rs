import static com.actelion.research.chem.AbstractDepictor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.generic.GenericRectangle;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.StringReader;
import java.util.List;
import java.util.stream.IntStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.w3c.dom.*;
import org.xml.sax.InputSource;

class DepictionTest {
  private static final int MARK = 0xff11cc99;
  private static final String METHANOL = "[13CH3]O";
  private static final int MODE = cModeInflateToMaxAVBL | 44;

  private static List<Element> nodes(Document doc, String name) {
    var list = doc.getElementsByTagName(name);
    return IntStream.range(0, list.getLength()).mapToObj(i -> (Element) list.item(i)).toList();
  }

  private static List<String> labels(Document doc) {
    return nodes(doc, "text").stream().map(Element::getTextContent).sorted().toList();
  }

  private static int coord(Element e, String key) {
    return Integer.parseInt(e.getAttribute(key));
  }

  private static Document svg(String s, int mode, int color) throws Exception {
    var m = Runner.parse(s);
    var d = new SVGDepictor(m, mode, "example");
    if (color != 0) d.setAtomHighlightColors(new int[] {color, 0}, null);
    d.validateView(null, new GenericRectangle(0, 0, 320, 200), MODE);
    d.paint(null);
    var f = DocumentBuilderFactory.newInstance();
    f.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
    var doc = f.newDocumentBuilder().parse(new InputSource(new StringReader(d.toString())));
    Element root = doc.getDocumentElement();
    assertEquals("0 0 320 200", root.getAttribute("viewBox"));
    assertEquals("320px", root.getAttribute("width"));
    assertEquals("200px", root.getAttribute("height"));
    for (Element t : nodes(doc, "text")) {
      assertTrue(coord(t, "x") > 0 && coord(t, "x") < 320);
      assertTrue(coord(t, "y") > 0 && coord(t, "y") < 200);
    }
    return doc;
  }

  @Test
  void isotopeAndHydrogen() throws Exception {
    var doc = svg(METHANOL, 0, 0);
    assertEquals(List.of("13", "3", "C", "H", "H", "O"), labels(doc));
    var mass = label(doc, "13");
    var carbon = label(doc, "C");
    assertTrue(coord(mass, "x") < coord(carbon, "x"));
    assertTrue(coord(mass, "y") < coord(carbon, "y"));
    assertTrue(coord(label(doc, "3"), "y") > coord(carbon, "y"));
    assertFalse(labels(svg("CO", 0, 0)).contains("13"));
    assertEquals(List.of("13", "C", "O"), labels(svg(METHANOL, cDModeNoImplicitHydrogen, 0)));
  }

  private static Element label(Document doc, String value) {
    return nodes(doc, "text").stream()
        .filter(e -> value.equals(e.getTextContent()))
        .findFirst()
        .orElseThrow();
  }

  @Test
  void mirrorWedges() throws Exception {
    var s = svg("I[C@](Br)(Cl)F", 0, 0);
    var r = svg("I[C@@](Br)(Cl)F", 0, 0);
    assertTrue(labels(s).containsAll(List.of("I", "Br", "Cl", "F", "S")));
    assertTrue(labels(r).containsAll(List.of("I", "Br", "Cl", "F", "R")));
    assertFalse(labels(s).contains("R"));
    assertFalse(labels(r).contains("S"));
    assertFalse(nodes(s, "polygon").isEmpty());
    assertTrue(nodes(r, "polygon").isEmpty());
    assertTrue(nodes(r, "line").size() > nodes(s, "line").size());
    var hidden = svg("I[C@](Br)(Cl)F", cDModeSuppressCIPParity, 0);
    assertFalse(labels(hidden).contains("S"));
    assertFalse(nodes(hidden, "polygon").isEmpty());
  }

  @Test
  void foregroundControl() throws Exception {
    // A transparent highlight should be indistinguishable from no highlight.
    var plain = svg(METHANOL, 0, 0);
    var clear = svg(METHANOL, 0, MARK & 0xffffff);
    assertEquals(labels(plain), labels(clear));
    for (String text : List.of("13", "C", "O")) {
      String foreground = label(plain, text).getAttribute("fill");
      assertEquals(foreground, label(clear, text).getAttribute("fill"));
      assertNotEquals("rgb(255,255,255)", foreground);
    }
    assertTrue(nodes(clear, "circle").stream().noneMatch(e -> e.hasAttribute("fill")));
  }

  @Test
  void highlightContrast() throws Exception {
    var doc = svg(METHANOL, 0, MARK);
    var background =
        nodes(doc, "circle").stream().filter(e -> e.hasAttribute("fill")).findFirst().orElseThrow();
    String fill = background.getAttribute("fill");
    assertEquals("rgb(17,204,153)", fill);
    Element atom =
        nodes(doc, "circle").stream()
            .filter(e -> "example:Atom:0".equals(e.getAttribute("id")))
            .findFirst()
            .orElseThrow();
    assertEquals(coord(atom, "cx"), coord(background, "cx"));
    assertEquals(coord(atom, "cy"), coord(background, "cy"));
    assertNotEquals(fill, label(svg(METHANOL, 0, 0), "C").getAttribute("fill"));
    assertNotEquals(fill, label(doc, "O").getAttribute("fill"));
    // depiction-001. A change in the pinned failure requires review.
    assertEquals(fill, label(doc, "C").getAttribute("fill"));
  }

  private static int pixels(int w, int h, int color) {
    var image = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB);
    Graphics2D g = image.createGraphics();
    try {
      g.setColor(Color.WHITE);
      g.fillRect(0, 0, w, h);
      g.setColor(Color.BLACK);
      var d = new Depictor2D(Runner.parse(METHANOL));
      d.setAtomHighlightColors(new int[] {color, 0}, null);
      d.validateView(g, new GenericRectangle(0, 0, w, h), MODE);
      d.paint(g);
    } finally {
      g.dispose();
    }
    int ink = 0, marked = 0;
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) {
        int rgb = image.getRGB(x, y);
        if (rgb == Color.WHITE.getRGB()) continue;
        assertTrue(x > 0 && x < w - 1 && y > 0 && y < h - 1, "ink touches viewport edge");
        ink++;
        if (rgb == MARK) marked++;
      }
    assertTrue(ink > 0);
    return marked;
  }

  @Test
  void rasterBounds() {
    for (int w : new int[] {160, 320}) {
      assertEquals(0, pixels(w, 120, MARK & 0xffffff));
      assertTrue(pixels(w, 120, MARK) > 0);
    }
  }
}
