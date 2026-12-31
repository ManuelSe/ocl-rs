import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.chem.mmp.*;
import com.google.gson.JsonParser;
import java.awt.image.BufferedImage;
import java.io.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;

class MmpPngTest {
  private static final boolean PIN = true;
  private static final byte[] IEND = HexFormat.of().parseHex("0000000049454e44ae426082");

  // Obtain examples of each length without relying on a particular PNG compressor or font.
  private static void checkLengths(Set<Integer> remainders) throws Exception {
    var encode = MMPReader.class.getDeclaredMethod("getB64Image", BufferedImage.class);
    encode.setAccessible(true);
    var missing = new HashSet<>(remainders);
    var random = new Random(1729);
    for (int size = 1; size <= 64 && !missing.isEmpty(); size++) {
      var image = new BufferedImage(size, 7, BufferedImage.TYPE_INT_ARGB);
      for (int y = 0; y < image.getHeight(); y++)
        for (int x = 0; x < size; x++) image.setRGB(x, y, random.nextInt());
      var bytes = new ByteArrayOutputStream();
      assertTrue(ImageIO.write(image, "png", bytes));
      int remainder = bytes.size() % 3;
      if (!missing.remove(remainder)) continue;
      byte[] png = bytes.toByteArray();
      assertArrayEquals(IEND, Arrays.copyOfRange(png, png.length - IEND.length, png.length));
      byte[] expected = PIN ? Arrays.copyOf(png, png.length - remainder) : png;
      assertEquals(Base64.getEncoder().encodeToString(expected), encode.invoke(null, image));
      if (remainder == 0) {
        String text = (String) encode.invoke(null, image);
        assertArrayEquals(png, com.actelion.research.util.Base64.decode(text));
      }
    }
    assertTrue(missing.isEmpty(), missing.toString());
  }

  @Test
  void alignedImages() throws Exception {
    checkLengths(Set.of(0));
  }

  private static StereoMolecule mol(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  private static String group(String smiles) {
    var m = mol(smiles);
    int r = m.addAtom(142);
    m.setAtomCustomLabel(r, "#");
    m.addBond(0, r, Molecule.cBondTypeSingle);
    return new Canonizer(m, Canonizer.ENCODE_ATOM_CUSTOM_LABELS).getIDCode();
  }

  private static final String KEY = group("CCCC"), FROM = group("O");
  private static final String ALCOHOL = mol("CCCCO").getIDCode();

  private static String export(String suffix) throws Exception {
    var sdf = new StringBuilder();
    int n = 0;
    for (String s : List.of("CCCCO", "CCCC" + suffix)) {
      var m = mol(s);
      m.setName("M" + (++n));
      sdf.append(new MolfileCreator(m).getMolfile())
          .append(">  <A>\n")
          .append(n)
          .append("\n\n$$$$\n");
    }
    var parser = new SDFileParser(new StringReader(sdf.toString()), new String[] {"A"});
    var text = new StringWriter();
    new MMP("tiny", parser, false).writeMMPFile(new PrintWriter(text));
    return text.toString();
  }

  private static MMPReader read(String data) throws Exception {
    return new MMPReader(new BufferedReader(new StringReader(data)), false);
  }

  @Test
  void completeImages() throws Exception {
    checkLengths(Set.of(1, 2));
    for (var suffix : List.of("Cl", "C", "N")) {
      var reader = read(export(suffix));
      var json =
          reader.getTransformationsJSON(
              ALCOHOL, new String[] {KEY}, FROM, 0, 0, MMPReader.SORT_BY_SIMILARITY);
      var rows = JsonParser.parseString(json).getAsJsonObject().getAsJsonArray("transformations");
      assertEquals(1, rows.size());
      String image = rows.get(0).getAsJsonObject().get("image").getAsString();
      byte[] png = Base64.getDecoder().decode(image);
      assertEquals("89504e470d0a1a0a", HexFormat.of().formatHex(png, 0, 8));
      assertEquals(580, java.nio.ByteBuffer.wrap(png).getInt(16));
      // Rendered PNG lengths depend on platform fonts, but IEND is fixed.
      int length = IEND.length;
      while (length > 0 && !Arrays.equals(png, png.length - length, png.length, IEND, 0, length))
        length--;
      assertTrue(length >= IEND.length - (PIN ? 2 : 0));
      if (PIN) assertEquals(0, png.length % 3);
    }
  }
}
