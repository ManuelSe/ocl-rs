import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;
import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.BondVector2IdCode;
import com.actelion.research.chem.properties.complexity.BitArray128;
import com.actelion.research.chem.shredder.Fragment;
import java.util.*;
import org.junit.jupiter.api.Test;

class BondSelectionTest {
    private static final boolean PIN = true;

    private static BitArray128 mask(int bits) {
        BitArray128 result = new BitArray128();
        for (int b = 0; b < 8; b++) if ((bits & (1<<b)) != 0) result.setBit(b);
        return result;
    }

    private static StereoMolecule query(String input) throws Exception {
        StereoMolecule m = new StereoMolecule();
        new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMARTS).parse(m, input);
        m.ensureHelperArrays(cHelperCIP);
        return m;
    }

    private static boolean matches(StereoMolecule query, String target) {
        var engine = new SSSearcher();
        engine.setMol(query, new SmilesParser().parseMolecule(target));
        return engine.isFragmentInMolecule();
    }

    @Test
    void discardedSite() throws Exception {
        for (String text : List.of("[C;R]CO", "OC[C;R]")) {
            StereoMolecule m = query(text);
            boolean first = text.startsWith("[");
            BitArray128 bits = mask(1 << m.getBond(1, first ? 2 : 0));
            var selector = new BondVector2IdCode(m);
            Fragment fragment = selector.getFragment(bits);
            assertEquals(1, fragment.getSize());
            assertEquals(selector.getFragmentIdCode(bits), fragment.getIdcode());
            assertEquals(selector.getFragment(bits, false), fragment);
            boolean unconstrained = !PIN || !first;
            assertEquals(unconstrained, matches(fragment.getMol(), "CO"));
            assertTrue(matches(fragment.getMol(), "OC1CC1"));
            assertFalse(matches(fragment.getMol(), "CN"));
            assertEquals(unconstrained, matches(selector.getFragment(bits,true).getMol(), "CCO"));
            assertEquals(unconstrained, selector.getFragmentIdCodeCarbonSkeleton(bits)
                    .equals(query("CC").getIDCode()));
        }
    }

    @Test
    void retainedSite() throws Exception {
        var m = query("[C;R]CO");
        var converter = new BondVector2IdCode(m);
        var part = converter.getFragment(mask(1));
        assertFalse(matches(part.getMol(), "CC"));
        assertTrue(matches(part.getMol(), "CC1CC1"));
        assertTrue(matches(part.getMol(), "C1CC1"));
        var expanded = converter.getFragment(mask(1),true);
        assertEquals(2, expanded.getSize());
        assertEquals(3, expanded.getMol().getAtoms());
        assertEquals(cAtomQFAny, expanded.getMol().getAtomQueryFeatures(2) & cAtomQFAny);
        assertFalse(matches(expanded.getMol(), "CCC"));
        assertTrue(matches(expanded.getMol(), "C1CC1"));
        assertEquals(cAtomQFNotChain, m.getAtomQueryFeatures(0));
        assertEquals(0, m.getAtomQueryFeatures(1));
        assertEquals(0, m.getAtomQueryFeatures(2));
    }

    @Test
    void ringEdges() {
        var m = new SmilesParser().parseMolecule("OC1CC1N");
        m.ensureHelperArrays(cHelperRings);
        int triangle = 1<<m.getBond(1,2) | 1<<m.getBond(2,3) | 1<<m.getBond(1,3);
        var converter = new BondVector2IdCode(m);
        for (int subset = 0; subset < 32; subset++) {
            int overlap = Integer.bitCount(subset & triangle);
            var bits = mask(subset);
            assertEquals(overlap == 1 || overlap == 2, converter.containsFragmentOpenRing(bits));
            if (subset == 0) continue;
            var simple = converter.getFragment(bits);
            assertEquals(Integer.bitCount(subset), simple.getSize());
            assertEquals(simple.getIdcode(), converter.getFragmentIdCode(bits));
            assertEquals(Integer.bitCount(subset), bits.getBitsSet());
            var marked = converter.getFragment(bits,true);
            boolean[] used = new boolean[5];
            for (int b=0; b<5; b++) if ((subset & (1<<b)) != 0)
                for (int j=0; j<2; j++) used[m.getBondAtom(j,b)] = true;
            int cut = 0;
            for (int[] e : new int[][]{{0,1},{1,2},{2,3},{1,3},{3,4}})
                if (used[e[0]] != used[e[1]]) cut++;
            assertEquals(simple.getSize()+cut, marked.getSize());
            assertEquals(simple.getMol().getAtoms()+cut, marked.getMol().getAtoms());
        }
    }

    @Test
    void fragmentIdentity() {
        var a = new Fragment("a");
        var b = new Fragment("a","coords");
        assertEquals(a, b);
        assertEquals(a.hashCode(),b.hashCode());
        assertNotEquals(a, new Fragment("b"));
        assertNotEquals(a, "a");
        assertNull(a.getMol());
        assertEquals("coords", b.getCoordinates());
        a.setFrequencyOnePerMol(2);
        a.setFrequencySumAll(7);
        a.incrementFrequencyOnePerMol();
        a.incrementFrequencySumAll();
        a.setSize(3);
        assertEquals(3, a.getFrequencyOnePerMol());
        assertEquals(8, a.getFrequencySumAll());
        assertEquals(3, a.getSize());
        assertEquals(a, b);
    }
}
