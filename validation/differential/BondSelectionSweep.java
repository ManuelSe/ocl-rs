import static com.actelion.research.chem.Molecule.*;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mcs.BondVector2IdCode;
import com.actelion.research.chem.properties.complexity.BitArray128;
import java.util.Arrays;

/** Four-carbon paths with one query site, identified independently by atom maps. */
public class BondSelectionSweep {
    private static final int[] LEVELS = {
        cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP
    };
    private static final long[] FLAGS = {
        0, cAtomQFNotChain, cAtomQFAromatic, cAtomQFNotChain | cAtomQFAromatic, cAtomQFNot0Hydrogen
    };
    private final int[][] counts = new int[FLAGS.length][4];

    private static StereoMolecule chain(String order, int site, long flag, int level) {
        var m = new StereoMolecule();
        m.setFragment(true);
        for (int i = 0; i < 4; i++) {
            int atom = m.addAtom(6);
            m.setAtomMapNo(atom, order.charAt(i) - '0' + 1, false);
        }
        for (int e = 0; e < 3; e++)
            m.addBond(order.indexOf('0' + e), order.indexOf('1' + e), cBondTypeSingle);
        m.setAtomQueryFeature(order.indexOf('0' + site), flag, true);
        m.ensureHelperArrays(level);
        return m;
    }

    private static boolean check(StereoMolecule fragment, int selected, int site,
                                 long flag, boolean markers) {
        boolean match = true;
        int sites = 0, wildcards = 0;
        for (int i = 0; i < fragment.getAtoms(); i++) {
            int id = fragment.getAtomMapNo(i) - 1;
            long actual = fragment.getAtomQueryFeatures(i);
            if (id == -1) {
                if ((actual & cAtomQFAny) == 0) throw new AssertionError("unmapped atom");
                wildcards++;
                continue;
            }
            if (id < 0 || id > 3 || (sites & (1 << id)) != 0)
                throw new AssertionError("invalid or duplicate atom map");
            sites |= 1 << id;
            match &= actual == (id == site ? flag : 0);
        }
        int expected = selected | (selected << 1);
        int cut = 0;
        for (int e = 0; e < 3; e++) {
            boolean left = (expected & (1 << e)) != 0;
            boolean right = (expected & (2 << e)) != 0;
            if (left != right) cut++;
        }
        if (sites != expected || wildcards != (markers ? cut : 0))
            throw new AssertionError("endpoints or boundary count");
        return match;
    }

    private void trial(String order, int k, int site, int level) {
        StereoMolecule m = chain(order, site, FLAGS[k], level);
        var converter = new BondVector2IdCode(m);
        for (int sel = 1; sel <= 7; sel++) {
            for (int wild = 0; wild <= 1; wild++) {
                var bits = new BitArray128();
                for (int e = 0; e < 3; e++) if ((sel & (1 << e)) != 0) bits.setBit(e);
                var result = converter.getFragment(bits, wild == 1).getMol();
                counts[k][2 * wild]++;
                if (!check(result, sel, site, FLAGS[k], wild == 1)) counts[k][2 * wild + 1]++;
            }
        }
        for (int i = 0; i < 4; i++)
            if (m.getAtomQueryFeatures(i) != (order.charAt(i) - '0' == site ? FLAGS[k] : 0))
                throw new AssertionError("source flags");
    }

    private void permute(String order) {
        if (order.length() < 4) {
            for (char c = '0'; c <= '3'; c++) if (order.indexOf(c) == -1) permute(order + c);
            return;
        }
        for (int k = 0; k < FLAGS.length; k++)
            for (int site = 0; site < 4; site++)
                for (int level : LEVELS) trial(order, k, site, level);
    }

    public static void main(String[] args) {
        if (args.length != 1 || !(args[0].equals("original") || args[0].equals("corrected")))
            throw new IllegalArgumentException("Choose original or corrected");
        var sweep = new BondSelectionSweep();
        sweep.permute("");
        for (int k = 0; k < FLAGS.length; k++) {
            int misses = args[0].equals("original") && k >= 1 && k <= 3 ? 672 : 0;
            System.out.println(Arrays.toString(sweep.counts[k]));
            if (!Arrays.equals(new int[]{2688,misses,2688,misses}, sweep.counts[k]))
                throw new AssertionError("query flag " + FLAGS[k]);
        }
    }
}
