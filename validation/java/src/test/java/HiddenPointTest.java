import static org.junit.jupiter.api.Assertions.*;
import static com.actelion.research.chem.descriptor.flexophore.MolDistHistHelper.*;
import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class HiddenPointTest {
    private static final boolean PIN = true;

    private static byte[] hist(int bin, int count) {
        byte[] h = new byte[80];
        h[bin] = (byte)count;
        return h;
    }

    private static MolDistHist compact(int... types) {
        MolDistHist m = new MolDistHist(types.length);
        for (int type : types) {
            PPNode p = new PPNode();
            p.add(type);
            p.realize();
            m.addNode(p);
        }
        for (int i=0; i<types.length; i++)
            for (int j=i+1; j<types.length; j++) m.setDistHist(i,j,hist(6*i+j,100));
        m.realize();
        assertTrue(m.check());
        return m;
    }

    private static MolDistHistVizHiddenPPPoints view(boolean ion) {
        Molecule3D mol = new Molecule3D();
        if (ion) mol.addAtom(11);
        for (int i=0; i<5; i++) {
            int a = mol.addAtom(6);
            if (i!=0) mol.addBond(a-1,a,1);
        }
        MolDistHistViz source = new MolDistHistViz(5,mol);
        for (int i=0; i<5; i++) {
            PPNodeViz node = new PPNodeViz();
            node.add(6+i);
            node.addIndexOriginalAtom(ion ? i+1 : i);
            source.addNode(node);
            for (int j=0; j<i; j++) source.setDistHist(j,i,hist(6*j+i,100));
        }
        source.realize();
        return new MolDistHistVizHiddenPPPoints(source);
    }

    @Test void subsets() {
        for (int mask=0; mask<32; mask++) {
            var h = view(false);
            List<Integer> visible = new ArrayList<>();
            int mandatory=0;
            for (int i=0; i<5; i++) {
                if (i%2==0) h.addMandatoryPharmacophorePoint(i);
                if ((mask & (1<<i))!=0) {
                    h.addHiddenPharmacophorePoint((byte)i);
                    h.addHiddenPharmacophorePoint((byte)i);
                } else {
                    visible.add(i);
                    if (i%2==0) mandatory++;
                }
            }
            assertEquals(visible.size(),h.getSizeSkipHidden());
            assertEquals(mandatory,h.getNumInevitablePharmacophorePointsSkipHidden());
            for (int i=0; i<visible.size(); i++) {
                int a=visible.get(i);
                assertSame(h.getNode(a),h.getNodeSkipHidden(i));
                assertEquals(a%2==0,h.isInevitablePharmacophorePointSkipHidden(i));
                for (int j=0; j<i; j++) {
                    int b=visible.get(j);
                    byte[] expected=hist(6*b+a,100);
                    assertArrayEquals(expected,h.getDistHistSkipHidden(i,j));
                    assertArrayEquals(expected,h.getDistHistSkipHidden(j,i,new byte[80]));
                    assertEquals((6*b+a)/80.0,h.getRelMaxDistInHistSkipHidden(j,i));
                }
            }
            var copy = new MolDistHistVizHiddenPPPoints(h);
            h.resetHiddenPharmacophorePoints();
            assertEquals(visible.size(),copy.getSizeSkipHidden());
            assertEquals(5,h.getSizeSkipHidden());
            assertEquals(5-visible.size(),copy.getHashSetHiddenIndex().size());
            assertTrue(copy.toStringHiddenAndInevitable().contains("Num hidden "+(5-visible.size())));
        }
    }

    @Test void mandatory() {
        var h = view(false);
        h.addHiddenPharmacophorePoint((byte)2);
        h.addMandatoryPharmacophorePoint(2);
        assertTrue(h.isInevitablePharmacophorePointAbsolute(2));
        assertFalse(h.isHiddenPharmacophorePointAbsolute((byte)2));
        h.removeInevitablePharmacophorePoint(2);
        assertFalse(h.isInevitablePharmacophorePointAbsolute(2));
        h.addHiddenPharmacophorePoint((byte)1);
        h.removeHiddenPharmacophorePoint((byte)1);
        assertEquals(5,h.getSizeSkipHidden());
    }

    @Test void deepCopy() {
        var h=view(false);
        h.addHiddenPharmacophorePoint((byte)1);
        h.addMandatoryPharmacophorePoint(3);
        var v=h.getMolDistHistVizSkipHidden();
        assertEquals(4,v.getNumPPNodes());
        assertNotSame(h.getMolecule(),v.getMolecule());
        assertTrue(v.isMandatoryPharmacophorePoint(2));
        assertNotSame(h.getNode(3),v.getNode(2));
        assertArrayEquals(hist(16,100),v.getDistHist(1,3));
        v.setDistHist(1,3,hist(19,100));
        assertArrayEquals(hist(16,100),h.getDistHist(2,4));
    }

    @Test void sourceIndices() {
        var h=new MolDistHistVizHiddenPPPoints(compact(6,7,8));
        h.addHiddenPharmacophorePoint((byte)0);
        var ion=view(true);
        if (PIN) {
            assertThrows(NullPointerException.class,h::getMolDistHistVizSkipHidden);
            assertThrows(RuntimeException.class,ion::getMolDistHistVizSkipHidden);
        } else {
            var copy=h.getMolDistHistVizSkipHidden();
            assertNull(copy.getMolecule());
            assertEquals(2,copy.getNumPPNodes());
            assertArrayEquals(hist(8,100),copy.getDistHist(0,1));
            var kept=ion.getMolDistHistVizSkipHidden();
            assertEquals(6,kept.getMolecule().getAllAtoms());
            assertEquals(11,kept.getMolecule().getAtomicNo(0));
            for (int i=0; i<5; i++) assertArrayEquals(new int[]{i+1},kept.getNode(i).getArrayIndexOriginalAtoms());
        }
    }

    @Test void hiddenSet() {
        var h=view(false);
        h.addHiddenPharmacophorePoint((byte)0);
        h.getHashSetHiddenIndex().clear();
        assertEquals(PIN ? 5 : 4,h.getSizeSkipHidden());
        assertSame(h.getNode(1),h.getNodeSkipHidden(0));
        assertEquals(!PIN,h.isHiddenPharmacophorePointAbsolute((byte)0));
    }

    @Test void exchange() {
        var h=view(false);
        var node=h.getNode(0);
        h.addHiddenPharmacophorePoint((byte)0);
        h.swapNodes(0,2);
        assertSame(node,h.getNode(2));
        assertEquals(!PIN,h.isHiddenPharmacophorePointAbsolute((byte)2));
        assertEquals(PIN,h.isHiddenPharmacophorePointAbsolute((byte)0));
        h.canonize();
        assertTrue(h.isHiddenPharmacophorePointAbsolute((byte)0));
    }

    @Test void bounds() {
        var h=view(false);
        h.addHiddenPharmacophorePoint((byte)0);
        if (PIN) {
            assertSame(h.getNode(4),h.getNodeSkipHidden(4));
            h.addHiddenPharmacophorePoint((byte)5);
            assertEquals(3,h.getSizeSkipHidden());
        } else {
            assertThrows(IndexOutOfBoundsException.class,() -> h.getNodeSkipHidden(4));
            assertThrows(IndexOutOfBoundsException.class,() -> h.getDistHistSkipHidden(4,1));
            assertThrows(IndexOutOfBoundsException.class,() -> h.getDistHistSkipHidden(1,4,new byte[80]));
            assertThrows(IndexOutOfBoundsException.class,() -> h.getRelMaxDistInHistSkipHidden(4,1));
            assertThrows(IndexOutOfBoundsException.class,() -> h.isInevitablePharmacophorePointSkipHidden(4));
            assertThrows(IndexOutOfBoundsException.class,() -> h.addHiddenPharmacophorePoint((byte)5));
            assertThrows(IndexOutOfBoundsException.class,() -> h.addHiddenPharmacophorePoint((byte)-1));
            assertEquals(4,h.getSizeSkipHidden());
        }
    }

    @Test void weights() {
        var h=view(false);
        h.addHiddenPharmacophorePoint((byte)1);
        h.setNodeWeight(2,2);
        var v=h.getMolDistHistVizSkipHidden();
        assertEquals(PIN ? 1 : 2,v.getWeightPharmacophorePoint(1));
        assertEquals(2,h.getWeightPharmacophorePoint(2));
    }

    @Test void blocks() {
        var a=compact(6,7);
        var b=compact(8,9,10);
        var m=assemble(a,b);
        byte[] flat=new byte[80];
        Arrays.fill(flat,(byte)1);
        for (int i=0; i<5; i++) for (int j=i+1; j<5; j++) {
            byte[] expected=i<2 ? (j<2 ? hist(1,100) : flat) : hist(6*(i-2)+j-2,100);
            assertArrayEquals(expected,m.getDistHist(i,j));
        }
        assertEquals(10,toStringDistHist(m).lines().count());
        assertTrue(isZero(new byte[80]));
        assertFalse(isZero(flat));
        setDistHistToOne(m);
        for (int i=0; i<5; i++) for (int j=0; j<i; j++)
            assertArrayEquals(flat,m.getDistHist(i,j));
        assertArrayEquals(hist(1,100),a.getDistHist(0,1));
        assertArrayEquals(hist(8,100),b.getDistHist(1,2));
    }

    @Test void nodeOnly() {
        var empty=getEmptyMolDistHist();
        assertTrue(isEmptyMolDistHist(empty));
        assertEquals(0,getNumNodesNotEmpty(null));
        assertEquals(0,getNumNodesNotEmpty(empty));
        var a=compact(6,7);
        var b=compact(8);
        assertEquals(1,getNumNodesNotEmpty(b));
        assertEquals(2,getNumNodesNotEmpty(a));
        assertNull(assembleNoDistHist(empty));
        var c=assembleNoDistHist(a,b,empty);
        var d=assembleNoDistHist(b,a);
        assertTrue(areNodesEqual(c,d));
        assertFalse(areNodesEqual(a,b));
        assertFalse(areNodesEqual(a,compact(6,8)));
        var e=createFromNodes(List.of(b.getNode(0),a.getNode(0),a.getNode(1)));
        assertTrue(areNodesEqual(c,e));
        assertEquals(0,getComparator().compare(c,d));
        assertTrue(getComparator().compare(a,b)>0);
        assertTrue(getComparator().compare(b,a)<0);
        assertNotEquals(0,getComparator().compare(a,compact(6,9)));
        assertSame(b,toArray(List.of(a,b,c))[1]);
    }

    @Test void normalization() {
        var m=compact(6,8,9);
        m.setDistHist(0,1,hist(3,98));
        m.setDistHist(0,2,hist(9,97));
        reNormalizeDistHist(m,2);
        assertArrayEquals(hist(3,98),m.getDistHist(0,1));
        assertArrayEquals(hist(9,100),m.getDistHist(0,2));
        assertArrayEquals(hist(8,100),m.getDistHist(1,2));
    }
}
