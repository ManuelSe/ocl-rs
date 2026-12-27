import static com.actelion.research.chem.AbstractDepictor.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.gui.generic.*;
import com.actelion.research.gui.swing.SwingDrawContext;
import java.awt.Color;
import java.awt.image.BufferedImage;
import java.io.StringReader;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;
import org.w3c.dom.*;
import org.xml.sax.*;
import org.xml.sax.helpers.DefaultHandler;

@Isolated // The three style factors and automatically allocated IDs are static.
class SvgSemanticsTest {
  private static final boolean PIN = true;
  private static final GenericRectangle FRAME = new GenericRectangle(0, 0, 240, 180);
  private static final int MODE = cModeInflateToMaxAVBL | 44;
  private static final int MARK = 0xff1199dd;

  private static StereoMolecule pair(int type) {
    var m = new StereoMolecule();
    m.addAtom(0., 0.);
    m.addAtom(1., 0.);
    m.addBond(0, 1, type);
    return m;
  }

  private static SVGDepictor plain(StereoMolecule m) {
    var d = new SVGDepictor(m, "sample");
    d.setLegacyMode(false);
    return d;
  }

  private static String paint(SVGDepictor d, GenericRectangle frame, int mode) {
    d.validateView(null, frame, mode);
    d.paint(null);
    return d.toString();
  }

  private static Element parse(String svg) throws Exception {
    var factory = DocumentBuilderFactory.newInstance();
    factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
    var builder = factory.newDocumentBuilder();
    builder.setErrorHandler(new DefaultHandler());
    return builder.parse(new InputSource(new StringReader(svg))).getDocumentElement();
  }

  private static Element render(SVGDepictor d) throws Exception {
    return parse(paint(d, FRAME, MODE));
  }

  private static List<Element> elements(Element root, String tag) {
    var nodes = root.getElementsByTagName(tag);
    var result = new ArrayList<Element>();
    for (int i = 0; i < nodes.getLength(); i++) result.add((Element) nodes.item(i));
    return result;
  }

  private static List<String> labels(Element root) {
    return elements(root, "text").stream().map(Node::getTextContent).sorted().toList();
  }

  private static int coord(Element e, String attr) {
    return Integer.parseInt(e.getAttribute(attr));
  }

  private static List<Element> events(Element root) {
    return elements(root, "*").stream().filter(e -> e.getAttribute("class").equals("event")).toList();
  }

  @Test
  void overlays() throws Exception {
    for (int type : new int[] {cBondTypeSingle, cBondTypeDouble, cBondTypeTriple}) {
      var m = pair(type);
      var d = new SVGDepictor(m, "pair");
      var doc = render(d);
      var hit = events(doc);
      assertEquals(3, hit.size());
      assertEquals("pair:Bond:0", hit.get(0).getAttribute("id"));
      assertEquals("0", hit.get(0).getAttribute("stroke-opacity"));
      for (int i = 0; i < 2; i++) {
        var circle = hit.get(1 + i);
        assertEquals("pair:Atom:" + i, circle.getAttribute("id"));
        assertEquals("0", circle.getAttribute("fill-opacity"));
        assertEquals(SVGDepictor.DEFAULT_ELEM_WIDTH, coord(circle, "r"));
        assertEquals(98 + 44 * i, coord(circle, "cx"));
        assertEquals(90, coord(circle, "cy"));
        assertEquals(coord(circle, "cx"), coord(hit.get(0), "x" + (1 + i)));
        assertEquals(coord(circle, "cy"), coord(hit.get(0), "y" + (1 + i)));
      }
      var direct = render(plain(m));
      assertTrue(events(direct).isEmpty());
      assertEquals(1, elements(direct, "g").size());
      assertEquals(m.getBondOrder(0), elements(direct, "line").size());
      assertEquals(0, m.getAtomX(0));
      assertEquals(1, m.getAtomX(1));
    }
  }

  @Test
  void serialization() throws Exception {
    for (boolean legacy : new boolean[] {true, false}) {
      var d = new SVGDepictor(pair(cBondTypeSingle), "same");
      d.setLegacyMode(legacy);
      String first = paint(d, FRAME, MODE);
      assertEquals(legacy ? 3 : 0, events(parse(first)).size());
      String again = d.toString();
      if (!PIN) {
        assertEquals(first, again);
        d.setLegacyMode(!legacy);
        assertEquals(legacy ? 0 : 3, events(parse(d.toString())).size());
        d.setLegacyMode(legacy);
        assertEquals(first, d.toString());
      } else if (legacy) {
        var ids = events(parse(again)).stream().map(e -> e.getAttribute("id")).toList();
        assertEquals(6, ids.size());
        assertEquals(3, new HashSet<>(ids).size());
      } else assertThrows(SAXParseException.class, () -> parse(again));
    }
  }

  @Test
  void explicitId() throws Exception {
    var d = new SVGDepictor(pair(cBondTypeSingle), "explicit");
    d.validateView(null, FRAME, MODE);
    d.paint(null);
    new SVGDepictor(pair(cBondTypeDouble), null);
    var root = parse(d.toString());
    assertEquals("explicit", d.getId());
    assertEquals("explicit", root.getAttribute("id"));
    assertTrue(events(root).stream().allMatch(e -> e.getAttribute("id").startsWith("explicit:")));
  }

  @Test
  void implicitIds() throws Exception {
    var d = new SVGDepictor(pair(cBondTypeSingle), null);
    String original = d.getId();
    assertTrue(original.matches("mol[0-9]+"));
    d.validateView(null, FRAME, MODE);
    d.paint(null);
    var second = new SVGDepictor(pair(cBondTypeSingle), null);
    assertNotEquals(original, second.getId());
    assertEquals(PIN ? second.getId() : original, d.getId());
    var root = parse(d.toString());
    assertEquals(d.getId(), root.getAttribute("id"));
    for (var hit : events(root)) {
      assertTrue(hit.getAttribute("id").startsWith(original + ":"));
      assertEquals(!PIN, hit.getAttribute("id").startsWith(root.getAttribute("id") + ":"));
    }
  }

  @Test
  void atomText() throws Exception {
    var m = new SmilesParser().parseMolecule("[NH3+]C");
    var d = plain(m);
    String text = "α<&>\"'";
    d.setAtomText(new String[] {text, null});
    assertEquals(List.of("+," + text, "3", "H", "N"), labels(render(d)));
    assertEquals("α&lt;&amp;&gt;&quot;&apos;", SVGDepictor.escapeXML(text));
    assertEquals(1, m.getAtomCharge(0));
    var normal = plain(m);
    normal.setAtomText(null);
    assertEquals(List.of("+", "3", "H", "N"), labels(render(normal)));
    assertEquals(Color.WHITE, normal.getBackgroundColor());
    normal.setForegroundColor(Color.BLACK, Color.LIGHT_GRAY);
    assertEquals(Color.LIGHT_GRAY, normal.getBackgroundColor());
  }

  @Test
  void unicode() throws Exception {
    for (int cp : new int[] {0x1d400, 0x1f52c, 0x20000}) {
      String c = new String(Character.toChars(cp));
      String escaped = SVGDepictor.escapeXML(c + "&");
      assertEquals(PIN ? "" + (char) cp + c.charAt(1) + "&amp;" : c + "&amp;", escaped);
      var d = plain(pair(cBondTypeSingle));
      d.setAtomText(new String[] {c + "&"});
      String svg = paint(d, FRAME, MODE);
      if (PIN) assertThrows(SAXParseException.class, () -> parse(svg));
      else assertTrue(labels(parse(svg)).contains(c + "&"));
    }
  }

  private static double width(Element line) {
    return Double.parseDouble(line.getAttribute("style").split("stroke-width:")[1]);
  }

  @Test
  void styleControls() throws Exception {
    try {
      setLineWidthFactor(0.1);
      setTextSizeFactor(0.5);
      for (double spacing : new double[] {0.1, 0.2}) {
        setBondSpacingFactor(spacing);
        var doc = parse(paint(plain(pair(cBondTypeTriple)), FRAME, cModeInflateToMaxAVBL | 40));
        assertEquals(3, elements(doc, "line").size());
        var y = new TreeSet<Integer>();
        for (var line : elements(doc, "line")) {
          assertEquals(4, width(line));
          assertEquals(coord(line, "y1"), coord(line, "y2"));
          y.add(coord(line, "y1"));
        }
        assertEquals(Set.of(90, 90 - (int) (40 * spacing), 90 + (int) (40 * spacing)), y);
      }
      var m = pair(cBondTypeSingle);
      m.setAtomicNo(1, 8);
      var doc = parse(paint(plain(m), FRAME, cModeInflateToMaxAVBL | 40));
      assertEquals(20, coord(elements(doc, "text").get(0), "font-size"));
    } finally {
      setLineWidthFactor(0.06);
      setTextSizeFactor(0.6);
      setBondSpacingFactor(0.15);
    }
  }

  @Test
  void widths() throws Exception {
    for (int length : new int[] {12, 20, 24, 32, 44, 50, 60}) {
      var d = plain(pair(cBondTypeSingle));
      var doc = parse(paint(d, FRAME, cModeInflateToMaxAVBL | length));
      var line = elements(doc, "line").get(0);
      assertEquals(length, coord(line, "x2") - coord(line, "x1"));
      double wanted = Math.max(1, length * 6 / 100.);
      assertEquals(PIN ? Math.floor(wanted) : wanted, width(line));
    }
  }

  @Test
  void shifted() throws Exception {
    for (int x : new int[] {500, -500}) {
      for (int y : new int[] {300, -300}) {
        var d = new SVGDepictor(pair(cBondTypeSingle), "shifted");
        var doc = parse(paint(d, new GenericRectangle(x, y, 120, 96), MODE));
        double[] box = Arrays.stream(doc.getAttribute("viewBox").split(" ")).mapToDouble(Double::parseDouble).toArray();
        assertArrayEquals(new double[] {PIN ? 0 : x, PIN ? 0 : y, 120, 96}, box);
        var hits = events(doc);
        for (int i = 0; i < 2; i++) {
          int cx = coord(hits.get(1 + i), "cx"), cy = coord(hits.get(1 + i), "cy");
          assertEquals(x + 38 + 44 * i, cx);
          assertEquals(y + 48, cy);
          assertEquals(!PIN, cx >= box[0] && cx <= box[0] + box[2] && cy >= box[1] && cy <= box[1] + box[3]);
        }
      }
    }
  }

  @Test
  void transformedGeometry() throws Exception {
    var d = new SVGDepictor(pair(cBondTypeSingle), "direct");
    d.setTransformation(new DepictorTransformation(36, 50, 70));
    d.paint(null);
    var doc = parse(d.toString());
    assertEquals("0 0 400 400", doc.getAttribute("viewBox"));
    assertEquals(50, coord(events(doc).get(1), "cx"));
    assertEquals(86, coord(events(doc).get(2), "cx"));
    assertEquals(70, coord(events(doc).get(1), "cy"));
  }

  @Test
  void explicitTransform() throws Exception {
    for (int z : new int[] {7, 8, 17}) {
      var m = pair(cBondTypeSingle);
      m.setAtomicNo(1, z);
      var d = new SVGDepictor(m, "direct");
      d.setTransformation(new DepictorTransformation(36, 50, 70));
      if (PIN) {
        var e = assertThrows(NullPointerException.class, () -> d.paint(null));
        assertEquals("getStringWidth", e.getStackTrace()[0].getMethodName());
      } else {
        d.paint(null);
        var root = parse(d.toString());
        assertTrue(labels(root).contains(m.getAtomLabel(1)));
        assertEquals(86, coord(events(root).get(2), "cx"));
      }
    }
  }

  @Test
  void alkeneGeometry() throws Exception {
    for (boolean e : new boolean[] {false, true}) {
      var m = new SmilesParser().parseMolecule(e ? "F/C=C/F" : "F/C=C\\F");
      m.ensureHelperArrays(cHelperCIP);
      int b = m.getBond(1, 2);
      assertEquals(e ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(b));
      for (boolean visible : new boolean[] {false, true}) {
        var d = new SVGDepictor(m, visible ? 0 : cDModeSuppressCIPParity, "alkene");
        var doc = render(d);
        assertEquals(visible, labels(doc).contains(e ? "E" : "Z"));
        assertFalse(labels(doc).contains(e ? "Z" : "E"));
        var points = events(doc).stream().filter(x -> x.getTagName().equals("circle")).toList();
        assertEquals(4, points.size());
        int[] x = points.stream().mapToInt(v -> coord(v, "cx")).toArray();
        int[] y = points.stream().mapToInt(v -> coord(v, "cy")).toArray();
        int dx = x[2] - x[1], dy = y[2] - y[1];
        int f1 = dx * (y[0] - y[1]) - dy * (x[0] - x[1]);
        int f2 = dx * (y[3] - y[1]) - dy * (x[3] - x[1]);
        assertNotEquals(0, f1 * f2);
        assertEquals(e, f1 * f2 < 0);
        assertEquals(4, elements(doc, "line").size() - m.getAllBonds());
      }
    }
  }

  @Test
  void transparent() throws Exception {
    var d = plain(pair(cBondTypeSingle));
    d.setAtomHighlightColors(new int[] {0xff00, 0}, null);
    var doc = parse(paint(d, new GenericRectangle(0, 0, 60, 40), MODE));
    assertTrue(elements(doc, "circle").isEmpty());
    assertEquals(44, d.getAtomX(1) - d.getAtomX(0));
    var roomy = plain(pair(cBondTypeSingle));
    roomy.setAtomHighlightColors(new int[] {MARK, 0}, null);
    var circles = elements(render(roomy), "circle");
    assertEquals(1, circles.size());
    assertEquals(22, coord(circles.get(0), "r"));
    assertEquals("rgb(17,153,221)", circles.get(0).getAttribute("fill"));
  }

  @Test
  void highlightBounds() throws Exception {
    var frame = new GenericRectangle(0, 0, 60, 40);
    for (float[] radius : new float[][] {null, {1, 1}, {0.5f, 0.5f}}) {
      int[] colors = {MARK, 0xffdd9911};
      var d = plain(pair(cBondTypeSingle));
      d.setAtomHighlightColors(colors, radius);
      var circles = elements(parse(paint(d, frame, MODE)), "circle");
      assertEquals(2, circles.size());
      for (var c : circles) {
        int x = coord(c, "cx"), y = coord(c, "cy"), r = coord(c, "r");
        assertTrue(r > 0);
        assertEquals(!PIN, x - r >= 0 && x + r <= 60 && y - r >= 0 && y + r <= 40);
      }
      // Both horizontal margins include the radius and 0.1 bond lengths of padding.
      double r = radius == null ? 0.5 : 0.6 * radius[0];
      assertEquals(PIN ? 44 : 60 / (1.2 + 2 * r), d.getAtomX(1) - d.getAtomX(0), 1e-10);
      var g = new BufferedImage(60, 40, BufferedImage.TYPE_INT_ARGB).createGraphics();
      try {
        var context = new SwingDrawContext(g);
        var generic = new GenericDepictor(pair(cBondTypeSingle));
        generic.setAtomHighlightColors(colors, radius);
        generic.validateView(context, frame, MODE);
        double fade = radius == null ? 0.6 : 0.75 * radius[0];
        assertEquals(PIN ? 44 : 60 / (1.2 + 2 * fade), generic.getAtomX(1) - generic.getAtomX(0), 1e-10);
        generic.paint(context);
      } finally {
        g.dispose();
      }
    }
  }

  private static StereoMolecule query(int z, long mask) {
    var m = new StereoMolecule();
    m.addAtom(z);
    m.setFragment(true);
    if (mask != 0) m.setAtomQueryFeature(0, mask, true);
    return m;
  }

  private static void indicator(StereoMolecule m, boolean force, boolean marker, String label) throws Exception {
    var d = new SVGDepictor(m, force ? cDModeHiliteAllQueryFeatures : 0, "query");
    d.setLegacyMode(false);
    var doc = render(d);
    var circles = elements(doc, "circle");
    assertEquals(marker ? 1 : 0, circles.size());
    if (marker) {
      assertEquals("rgb(255,160,0)", circles.get(0).getAttribute("fill"));
      assertEquals((int) d.getAtomX(0), coord(circles.get(0), "cx"));
      assertEquals((int) d.getAtomY(0), coord(circles.get(0), "cy"));
    }
    assertTrue(labels(doc).contains(m.getAtomLabel(0)));
    assertEquals(label == null ? 1 : 2, labels(doc).size());
    if (label != null) assertTrue(labels(doc).contains(label));
  }

  @Test
  void queryLabels() throws Exception {
    indicator(query(8, 0), false, false, null);
    indicator(query(8, 0), true, false, null);
    indicator(query(8, cAtomQFNotCharge0 | cAtomQFNotChargeNeg), false, false, "c+");
    indicator(query(7, cAtomQFNot0Hydrogen), true, true, "h>0");
    indicator(query(6, cAtomQFNot3Hydrogen), false, false, "h<3");
    indicator(query(6, cAtomQFNotChain), false, false, "r");
    indicator(query(7, cAtomQFNot1Hydrogen), true, true, null);
  }

  private static void matches(StereoMolecule q, int mask, List<String> cases) {
    var search = new SSSearcher();
    search.setFragment(q);
    for (int i = 0; i < cases.size(); i++) {
      search.setMolecule(new SmilesParser().parseMolecule(cases.get(i)));
      assertEquals((mask & (1 << i)) == 0, search.isFragmentInMolecule(), cases.get(i));
    }
  }

  // Positions in each string follow the hand-written SMILES. A dash denotes a non-carbon atom.
  private record Target(String smiles, String buckets) {}

  private static void carbonMasks(int shift, int categories, Map<Integer, String> labels, Target... cases)
      throws Exception {
    var molecules = new SmilesParser();
    int all = (1 << categories) - 1;
    for (int allowed = 1; allowed < all; allowed++) {
      long features = (long) (all ^ allowed) << shift;
      var q = query(6, features);
      var search = new SSSearcher();
      search.setFragment(q);
      for (var target : cases) {
        var m = molecules.parseMolecule(target.smiles());
        assertEquals(target.buckets().length(), m.getAllAtoms());
        search.setMolecule(m);
        int count = search.findFragmentInMolecule(SSSearcher.cCountModeRigorous, SSSearcher.cDefaultMatchMode);
        var found = new HashSet<Integer>();
        for (var match : search.getMatchList()) assertTrue(found.add(match[0]));
        assertEquals(count, found.size());
        for (int i = 0; i < m.getAllAtoms(); i++) {
          char bucket = target.buckets().charAt(i);
          assertEquals(bucket != '-', m.getAtomicNo(i) == 6);
          boolean expected = bucket != '-' && (allowed & (1 << (bucket - '0'))) != 0;
          assertEquals(expected, found.contains(i), target.smiles() + " atom " + i + " mask " + allowed);
        }
      }
      String label = labels.get(allowed);
      indicator(q, false, !PIN && label == null, label);
      indicator(q, true, true, label);
      assertEquals(features, q.getAtomQueryFeatures(0));
    }
  }

  private static Map<Integer, String> neighbourLabels(boolean electronegative) {
    // Keys are sets of allowed counts. For example 0b01110 permits one, two and three.
    String p = electronegative ? "e" : "n";
    var map = new HashMap<Integer, String>();
    map.put(0b00010, p + "1");
    map.put(0b00100, p + "2");
    map.put(0b01000, p + "3");
    map.put(0b00111, p + "<3");
    map.put(0b01111, p + "<4");
    map.put(0b11100, p + ">1");
    map.put(0b11000, p + ">2");
    map.put(0b10000, p + ">3");
    map.put(0b00110, p + "1-2");
    map.put(0b01110, p + "1-3");
    map.put(0b01100, p + "2-3");
    if (electronegative) {
      map.put(0b00001, "e0");
      map.put(0b00011, "e<2");
      map.put(0b11110, "e>0");
    }
    return map;
  }

  @Test
  void missingQueryMarks() throws Exception {
    String[] charge = {null, null, null, "c+", null, "c0", "c-"};
    for (int mask = 1; mask < charge.length; mask++) {
      var q = query(8, (long) mask << cAtomQFChargeShift);
      matches(q, mask, List.of("[OH-]", "O", "[OH3+]"));
      indicator(q, false, !PIN && charge[mask] == null, charge[mask]);
      indicator(q, true, true, charge[mask]);
    }
    String[] hydrogen = {null, "h>0", null, "h>1", null, null, null, "h>2",
        "h<3", "h1-2", null, "h2", "h<2", "h1", "h0"};
    for (int mask = 1; mask < hydrogen.length; mask++) {
      var q = query(7, (long) mask << cAtomQFHydrogenShift);
      matches(q, mask, List.of("N(C)(C)C", "N(C)C", "NC", "N"));
      indicator(q, false, !PIN && hydrogen[mask] == null, hydrogen[mask]);
      indicator(q, true, true, hydrogen[mask]);
    }
    carbonMasks(cAtomQFPiElectronShift, 3, Map.of(1, "pi0", 2, "pi1", 4, "pi2", 6, "pi>0"),
        new Target("C", "0"), new Target("C=C", "11"), new Target("C#N", "2-"), new Target("C=C=C", "121"));
    carbonMasks(cAtomQFNeighbourShift, 5, neighbourLabels(false),
        new Target("C", "0"), new Target("CC", "11"), new Target("CCC", "121"),
        new Target("CC(C)C", "1311"), new Target("CC(C)(C)C", "14111"));
    carbonMasks(cAtomQFENeighbourShift, 5, neighbourLabels(true),
        new Target("CC", "00"), new Target("CF", "1-"), new Target("FCF", "-2-"),
        new Target("FC(F)F", "-3--"), new Target("FC(F)(F)F", "-4---"));
    // Ring-bond categories 0, 1, 2 and 3 mean chain, two, three and four ring bonds.
    carbonMasks(cAtomQFRingStateShift, 4,
        Map.of(1, "!r", 2, "rb2", 4, "rb3", 8, "rb4", 3, "rb<3", 14, "r"),
        new Target("CC", "00"), new Target("C1CC1", "111"),
        new Target("C12CC1C2", "2121"), new Target("C12(CC1)CC2", "31111"));
    indicator(query(6, cAtomQFNot0Neighbours | cAtomQFNot0PiElectrons), false, !PIN, "pi>0");
    var smarts = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMARTS).parseMolecule("[O;!H1]");
    assertEquals(cAtomQFNot1Hydrogen, smarts.getAtomQueryFeatures(0));
    indicator(smarts, false, !PIN, null);
    indicator(query(7, cAtomQFNot1Hydrogen | cAtomQFNotCharge0), false, !PIN, null);
  }
}
