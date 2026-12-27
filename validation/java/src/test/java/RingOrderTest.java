import static org.junit.jupiter.api.Assertions.*;
import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RingOrderTest {
    @Test void joinedCycles() throws Exception {
        for (int n=3; n<=8; n++) {
            for (int m=3; m<=8; m++) {
                var mol = new SmilesParser().parseMolecule(
                        "C1"+"C".repeat(n-1)+"1C2"+"C".repeat(m-1)+"2");
                mol.ensureHelperArrays(Molecule.cHelperRings);
                var rings = new RingHelper(mol);
                assertEquals(2, rings.getRingCollection().getSize());
                assertEquals(Math.max(n,m), rings.getLargestRingSize());
                assertEquals(Math.max(n,m), rings.getLargestRingSize(), "second read");
                assertEquals(n+m, mol.getAtoms());
                assertEquals(n+m+1, mol.getBonds());
            }
        }
    }

    @Test void identityModes() {
        String[] names = {"NORMAL","NOSTEREO","BACKBONE","TAUTOMER","NOSTEREO_TAUTOMER"};
        var modes = CanonizerUtil.IDCODE_TYPE.values();
        assertEquals(names.length,modes.length);
        for (int i=0; i<names.length; i++)
            assertSame(modes[i],CanonizerUtil.IDCODE_TYPE.valueOf(names[i]));
        assertThrows(IllegalArgumentException.class, () -> CanonizerUtil.IDCODE_TYPE.valueOf("normal"));
    }
}
