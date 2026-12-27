import static com.actelion.research.chem.descriptor.DescriptorHandlerBinarySkelSpheres.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.descriptor.*;
import java.math.BigInteger;
import java.util.*;
import org.junit.jupiter.api.Test;

class BinarySkeletonTest {
    private static final boolean PIN = true;
    private final DescriptorHandlerBinarySkelSpheres handler = new DescriptorHandlerBinarySkelSpheres();

    @Test void metadata() {
        assertSame(DescriptorConstants.DESCRIPTOR_BINARY_SKELETONSPHERES, handler.getInfo());
        assertEquals("10052017", handler.getVersion());
        assertTrue(handler.getInfo().isBinary);
        assertFalse(handler.getInfo().needsCoordinates);
        assertSame(getDefaultInstance(), getDefaultInstance());
        assertNotSame(getDefaultInstance(), getDefaultInstance().getThreadSafeCopy());
        assertInstanceOf(DescriptorHandlerBinarySkelSpheres.class, handler.getThreadSafeCopy());
    }

    // Count levels above eight start at 9, 10, 12, 16, 24, 40 and 72.
    private static int width(int n) {
        int w = Math.min(n, 8);
        for (int threshold : new int[]{9, 10, 12, 16, 24, 40, 72})
            if (n >= threshold) w++;
        return w;
    }

    private static int[] expected(byte[] counts) {
        BigInteger bits = BigInteger.ZERO;
        for (int i = 0; i < 512; i++) {
            int w = width(counts[2*i] + counts[2*i+1]);
            for (int j = 0; j < w; j++) bits = bits.setBit((i+j)%512);
        }
        int[] words = new int[16];
        for (int i = 0; i < words.length; i++) words[15-i] = bits.shiftRight(32*i).intValue();
        return words;
    }

    @Test void frequencyPairs() {
        byte[] counts = new byte[1024];
        for (int a = 0; a <= 63; a++) {
            for (int b = 0; b <= 63; b++) {
                int offset = 2*((a*64+b)%512);
                Arrays.fill(counts,(byte)0);
                counts[offset] = (byte)a;
                counts[offset+1] = (byte)b;
                assertArrayEquals(expected(counts), createDescriptorFromSkelSpheresArrayCompressed(counts));
            }
        }
    }

    @Test void circularOverlap() {
        byte[] counts = new byte[1024];
        counts[1023] = 8;
        counts[0] = 2;
        counts[61] = counts[60] = 63;
        byte[] original = counts.clone();
        int[] words = createDescriptorFromSkelSpheresArrayCompressed(counts);
        assertEquals(Integer.MIN_VALUE, words[0]);
        assertEquals(0xc000007f, words[15]);
        assertEquals(0x1fff, words[14]);
        assertArrayEquals(expected(counts), words);
        assertArrayEquals(original, counts);
    }

    private int[] make(String smiles) {
        return handler.createDescriptor(new SmilesParser().parseMolecule(smiles));
    }

    @Test void chemistry() {
        for (String[] pair : new String[][]{{"CCO", "OCC"}, {"c1ccccc1", "C1=CC=CC=C1"},
                {"CC(=O)[O-]", "[O-]C(C)=O"}, {"F[C@](Cl)(Br)I", "Cl[C@@](F)(Br)I"}}) {
            StereoMolecule mol = new SmilesParser().parseMolecule(pair[0]);
            String before = mol.getIDCode();
            byte[] counts = new DescriptorHandlerSkeletonSpheres().createDescriptor(mol);
            int[] words = handler.createDescriptor(mol);
            assertArrayEquals(expected(counts), words);
            assertArrayEquals(words, make(pair[1]));
            assertEquals(before, mol.getIDCode());
            assertArrayEquals(words, handler.decode(handler.encode(words)));
            assertEquals(1f, handler.getSimilarity(words, words));
        }
        assertFalse(Arrays.equals(make("CCO"), make("CCC")));
    }

    @Test void ordinary() {
        int[] a = new int[16], b = new int[16];
        a[0] = Integer.MIN_VALUE;
        b[15] = 1;
        assertEquals(0f, handler.getSimilarity(a,b));
        a[15] = 1;
        double transformed = 1 - Math.pow(1 - Math.pow(0.5, 0.7), 10.0/7);
        assertEquals((float)transformed, handler.getSimilarity(a,b));
        assertEquals(handler.getSimilarity(a,b), handler.getSimilarity(b,a));
        assertEquals(1f, handler.getSimilarity(a,a));
    }

    @Test void calibration() {
        double previous = 0;
        for (int i = 1; i <= 512; i++) {
            double next = correctionTS(i / 512.0);
            assertTrue(next > previous && next <= 1);
            previous = next;
        }
        // Legacy public utility, outside the similarity path.
        assertEquals(0, standardize(0));
        assertEquals(0.5, standardize(0.2));
        assertTrue(standardize(0.5) < 0);
        assertEquals(1, standardize(1));
    }

    @Test void emptyMolecule() {
        int[] zero = handler.createDescriptor(new StereoMolecule());
        assertArrayEquals(new int[16], zero);
        assertFalse(handler.calculationFailed(zero));
        assertTrue(Float.isNaN(handler.getSimilarity(zero,zero)));
        assertEquals(0f, handler.getSimilarity(zero,make("CCO")));
        assertNull(handler.createDescriptor(null));
        assertNull(createDescriptorFromSkelSpheresArrayCompressed(null));
        assertNull(createDescriptorFromSkelSpheresArrayCompressed(new byte[0]));
    }

    @Test void failureOrder() {
        int[] valid = make("CCO");
        int[] text = handler.decode(handler.encode(null));
        int[] bytes = handler.decode(DescriptorHandler.FAILED_BYTES);
        for (int[] failed : new int[][]{text,bytes,null}) {
            assertTrue(handler.calculationFailed(failed));
            if (!PIN) {
                assertEquals(0f, handler.getSimilarity(failed,valid));
                assertEquals(0f, handler.getSimilarity(valid,failed));
                assertEquals(0f, handler.getSimilarity(failed,failed));
            } else if (failed == null) {
                assertThrows(NullPointerException.class, () -> handler.getSimilarity(valid,failed));
                assertThrows(NullPointerException.class, () -> handler.getSimilarity(failed,valid));
            } else {
                assertTrue(Float.isNaN(handler.getSimilarity(failed,valid)));
                assertThrows(ArrayIndexOutOfBoundsException.class, () -> handler.getSimilarity(valid,failed));
                assertTrue(Float.isNaN(handler.getSimilarity(failed,failed)));
            }
        }
    }
}
