import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.*;
import com.actelion.research.chem.properties.complexity.ListWithIntVecIdCode;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class DescriptorInterchangeTest {
  private static StereoMolecule molecule(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(19);
    return p.parseMolecule(s);
  }

  @Test
  void handlerOwnership() {
    DescriptorHandler<int[], StereoMolecule> binary = new DescriptorHandlerBinarySkelSpheres();
    var copy = binary.getThreadSafeCopy();
    assertNotSame(binary, copy);
    var bits = binary.createDescriptor(molecule("CCO"));
    int[] saved = bits.clone();
    assertEquals(16, bits.length);
    assertTrue(Arrays.stream(bits).anyMatch(x -> x != 0));
    assertArrayEquals(bits, copy.createDescriptor(molecule("OCC")));
    assertArrayEquals(bits, copy.decode(binary.encode(bits)));
    assertFalse(Arrays.equals(bits, copy.createDescriptor(molecule("c1ccccc1"))));
    assertArrayEquals(saved, bits);

    DescriptorHandler<long[], StereoMolecule> all = new DescriptorHandlerAllFragmentsFP();
    var other = all.getThreadSafeCopy();
    assertNotSame(all, other);
    // Isolated carbon and oxygen have their own atomic-number bits.
    long[] expected = new long[32];
    expected[0] = (1L << 6) | (1L << 8);
    var isolated = other.createDescriptor(molecule("C.O"));
    assertArrayEquals(expected, isolated);
    assertArrayEquals(expected, all.decode(other.encode(isolated)));
    assertArrayEquals(expected, all.createDescriptor(molecule("O.C")));
    assertFalse(Arrays.equals(isolated, all.createDescriptor(molecule("CO"))));
  }

  @Test
  void metadata() {
    var plain = new SimilarityCalculatorInfo("Manual descriptor", "Manual");
    var descriptor =
        new DescriptorInfo(plain.name, plain.shortName, "2", 13, true, false, true, false);
    assertEquals("Manual descriptor", descriptor.name);
    assertEquals("2", descriptor.version);
    assertEquals(13, descriptor.type);
    assertTrue(descriptor.isBinary);
    assertFalse(descriptor.isVector);
    assertTrue(descriptor.isGraphSimilarity);
    assertFalse(descriptor.needsCoordinates);
    descriptor.shortName = "Local";
    assertEquals("Local Similarity", DescriptorHelper.getTagDescriptorSimilarity(descriptor));
    assertEquals("Manual Similarity", DescriptorHelper.getTagDescriptorSimilarity(plain));
  }

  @Test
  void idFields() throws IOException {
    String first = molecule("C[C@H](F)Cl").getIDCode(),
        second = molecule("C[C@@H](F)Cl").getIDCode();
    assertNotEquals(first, second);
    var input =
        new ByteArrayInputStream(
            (first + "\t\t" + second + "\t7 ").getBytes(StandardCharsets.US_ASCII));
    assertEquals(first, ListWithIntVecIdCode.parseString(input));
    assertEquals("", ListWithIntVecIdCode.parseString(input));
    assertEquals(second, ListWithIntVecIdCode.parseString(input));
    assertEquals('7', input.read());
  }

  @Test
  void serialPointIdentity() {
    // Only one requested mode. Cross-mode cache behaviour has a separate isolated test.
    IPPNodeSimilarity metric =
        PPNodeSimilarity.getInstance(-1, PPNodeSimilarity.SIMILARITY_MODE_HARD_THRESH);
    var a = new PPNode();
    a.add(390);
    a.add(392);
    a.add(390);
    a.realize();
    var b = new PPNode();
    b.add(392);
    b.add(390);
    b.add(390);
    b.realize();
    assertEquals(1, metric.getSimilarity(a, b), 1e-12);
    assertSame(
        metric, PPNodeSimilarity.getInstance(-1, PPNodeSimilarity.SIMILARITY_MODE_HARD_THRESH));
    assertEquals(1, metric.getSimilarity(b, a), 1e-12);
  }
}
