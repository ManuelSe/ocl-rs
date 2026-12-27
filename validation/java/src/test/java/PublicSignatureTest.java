import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.CommonSubGraphHelper;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.mapping.RootAtomPairSource;
import com.actelion.research.gui.clipboard.external.ChemDrawCDX;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.junit.jupiter.api.Test;
import smile.regression.RegressionTree;
import static org.junit.jupiter.api.Assertions.*;

class PublicSignatureTest {
    private static StereoMolecule chain(String smiles) throws Exception {
        StereoMolecule m = new SmilesParser().parseMolecule(smiles);
        m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
        return m;
    }

    @Test void largestPair() throws Exception {
        assertNull(CommonSubGraphHelper.getMCS(new Reaction(), null, new SSSearcher()));
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                Reaction r = new Reaction();
                for (int k = 0; k < 2; k++) {
                    r.addReactant(chain(k == i ? "CCCO" : "CC"));
                    r.addProduct(chain(k == j ? "CCCOC" : "CCN"));
                }
                Object winner = CommonSubGraphHelper.getMCS(r, null, new SSSearcher());
                assertEquals("MCS Result: R=" + i + " P=" + j + " #Atoms=4", winner.toString());
            }
        }
    }

    @Test void rootNeedsNeighbours() throws Exception {
        for (String smiles : List.of("C", "CO")) {
            StereoMolecule a = chain(smiles), b = chain(smiles);
            int n = a.getAtoms();
            int[] left = new int[n], right = new int[n];
            RootAtomPairSource source = new RootAtomPairSource(a, b, left, right, null);
            assertEquals(n, source.getMappableAtomCount());
            assertEquals(0, source.getManualMapCount());
            assertTrue(source.hasNextPairSequence());
            Object first = source.nextPair();
            if (n == 1) {
                assertNull(first);
                assertArrayEquals(new int[1], left);
                assertArrayEquals(new int[1], right);
            } else {
                assertNotNull(first);
            }
        }
    }

    @Test void twoLeaves() {
        double[][] x = {{0},{1},{2},{3},{4},{5}};
        double[] y = {2,2,2,8,8,8};
        RegressionTree tree = new RegressionTree(x, y, 2, 2);
        Object root = tree.getRoot();
        assertNotNull(root);
        assertSame(root, tree.getRoot());
        for (int i=0; i<x.length; i++)
            assertEquals(y[i], tree.predict(x[i]));
        RegressionTree rotated = new RegressionTree(
                new double[][]{{3},{4},{5},{0},{1},{2}}, new double[]{8,8,8,2,2,2}, 2, 2);
        for (int i=0; i<x.length; i++)
            assertEquals(y[i], rotated.predict(x[i]));
        assertThrows(IllegalArgumentException.class, () -> new RegressionTree(x, y, 1, 2));
    }

    @Test void dumpOrder() {
        ChemDrawCDX writer = new ChemDrawCDX();
        var outer = writer.new CDXReactionStep(new int[]{1}, new int[]{2});
        var inner = writer.new CDXReactionStep(new int[]{2}, new int[]{3});
        outer.add(inner);
        PrintStream saved = System.out;
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (PrintStream capture = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            System.setOut(capture);
            writer.dump(outer);
        } finally {
            System.setOut(saved);
        }
        assertEquals(String.join(System.lineSeparator(), outer.start(), inner.start(), "00 00", "00 00", ""),
                     bytes.toString(StandardCharsets.UTF_8));
    }
}
