import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.CDXParser;
import com.actelion.research.gui.clipboard.external.ChemDrawCDX;
import java.nio.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CdxBondOrderTest {
    private static final boolean PIN = true;
    private static final int[] TYPES = {0, Molecule.cBondTypeSingle, Molecule.cBondTypeDouble,
            Molecule.cBondTypeTriple, Molecule.cBondTypeQuadruple, Molecule.cBondTypeQuintuple};

    private static String xml(String order) {
        return "<CDXML><page><fragment id='1'><n id='2' p='0 0' Element='24'/>"
                + "<n id='3' p='2 0' Element='24'/><b id='4' B='2' E='3' Order='"
                + order + "'/></fragment></page></CDXML>";
    }

    private static StereoMolecule parse(String order) {
        var m = new StereoMolecule();
        assertTrue(new CDXParser().parse(m,xml(order)));
        assertEquals(2,m.getAllAtoms());
        assertEquals(1,m.getAllBonds());
        assertEquals(24,m.getAtomicNo(0));
        assertEquals(24,m.getAtomicNo(1));
        return m;
    }

    private static int written(int element, int order) {
        var m = new StereoMolecule();
        m.addAtom(element);
        m.addAtom(element);
        m.setAtomX(1,1);
        m.addBond(0,1,TYPES[order]);
        var bytes = new ChemDrawCDX().getChemDrawBuffer(m);
        assertEquals(order,m.getBondOrder(0));
        // One bond, three short properties, then four object terminators.
        var buffer = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        buffer.position(bytes.length - 36);
        assertEquals(0x8005,Short.toUnsignedInt(buffer.getShort()));
        buffer.getInt();
        Set<Integer> fields = new HashSet<>();
        int value = -1;
        for (int n=0; n<3; n++) {
            int key = Short.toUnsignedInt(buffer.getShort());
            fields.add(key);
            if (key == 0x0600) {
                assertEquals(2,buffer.getShort());
                value = Short.toUnsignedInt(buffer.getShort());
            } else {
                assertEquals(4,buffer.getShort());
                buffer.getInt();
            }
        }
        assertEquals(Set.of(0x0600,0x0604,0x0605),fields);
        assertEquals(0,buffer.getLong());
        return value;
    }

    // Synthetic little-endian document. Each chromium node has a position and element.
    private static byte[] binary(int orderBits) {
        ByteBuffer b = ByteBuffer.allocate(200).order(ByteOrder.LITTLE_ENDIAN);
        b.putLong(0x3030313044436a56L).putInt(0x01020304).putLong(0).putLong(0);
        b.putShort((short)0x8001).putInt(1).putShort((short)0x8003).putInt(2);
        for (int id : new int[]{3,4}) {
            b.putShort((short)0x8004).putInt(id);
            b.putInt(0x00020402).putShort((short)24);
            b.putInt(0x00080200).putInt(0).putInt((id-3)<<20).putShort((short)0);
        }
        b.putShort((short)0x8005).putInt(5);
        b.putInt(0x00040604).putInt(3).putInt(0x00040605).putInt(4);
        b.putInt(0x00020600).putShort((short)orderBits).putLong(0);
        return Arrays.copyOf(b.array(),b.position());
    }

    private static int decoded(int bits) {
        var mol = new StereoMolecule();
        assertTrue(new CDXParser().parse(mol,binary(bits)));
        assertEquals(2,mol.getAllAtoms());
        assertEquals(1,mol.getAllBonds());
        return mol.getBondType(0);
    }

    @Test void commonOrders() {
        for (int i=1; i<=3; i++) {
            assertEquals(1<<(i-1),written(24,i));
            assertEquals(TYPES[i],parse(""+i).getBondType(0));
            assertEquals(TYPES[i],decoded(1<<(i-1)));
        }
    }

    @Test void highOutput() {
        for (int metal : new int[]{24,42,74})
            for (int i=4; i<=5; i++)
                assertEquals(PIN ? 65535 : 1<<(i-1),written(metal,i));
    }

    @Test void highInput() {
        for (int i=4; i<=5; i++) {
            int type = PIN ? Molecule.cBondTypeMetalLigand : TYPES[i];
            assertEquals(type,parse(""+i).getBondType(0));
            assertEquals(type,decoded(1<<(i-1)));
            assertEquals(type,new CDXParser().getBondOrder(""+i));
        }
    }

    @Test void otherOrders() {
        for (String key : List.of("4.5","5.5","6","dative"))
            assertEquals(Molecule.cBondTypeMetalLigand,parse(key).getBondType(0));
        for (int bits : new int[]{0x0400,0x0800,0x0020,0x1000})
            assertEquals(Molecule.cBondTypeMetalLigand,decoded(bits));
    }
}
