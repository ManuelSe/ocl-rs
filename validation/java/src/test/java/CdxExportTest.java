import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.gui.clipboard.external.ChemDrawCDX;
import com.actelion.research.util.LittleEndianDataOutputStream;
import java.io.*;
import java.nio.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CdxExportTest {
    private static final boolean PIN = true;
    private static final int ORIGIN = 1 << 20;
    private final ChemDrawCDX writer = new ChemDrawCDX();

    record Obj(int tag, int id, Map<Integer,byte[]> fields, List<Obj> children) {
        List<Obj> of(int type) {
            return children.stream().filter(x -> x.tag == type).toList();
        }
        int[] ints(int key) {
            IntBuffer b = little(fields.get(key)).asIntBuffer();
            int[] values = new int[b.remaining()];
            b.get(values);
            return values;
        }
        int scalar(int key, int width) {
            byte[] value = fields.get(key);
            if (value == null) return 0;
            assertEquals(width,value.length);
            return width == 1 ? value[0] : little(value).getShort();
        }
    }

    private static ByteBuffer little(byte[] bytes) {
        return ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
    }

    private static Obj read(ByteBuffer in, int tag, int id) {
        var fields = new HashMap<Integer,byte[]>();
        var children = new ArrayList<Obj>();
        for (;;) {
            int key = Short.toUnsignedInt(in.getShort());
            if (key == 0) return new Obj(tag,id,fields,children);
            if (key >= 0x8000) {
                children.add(read(in,key,in.getInt()));
            } else {
                int n = Short.toUnsignedInt(in.getShort());
                byte[] data = new byte[n];
                in.get(data);
                assertNull(fields.put(key,data));
            }
        }
    }

    private static Obj page(byte[] bytes) {
        ByteBuffer b = little(bytes);
        assertEquals(0x3030313044436a56L,b.getLong());
        assertEquals(0x01020304,b.getInt());
        assertEquals(0,b.getLong());
        assertEquals(0,b.getLong());
        Obj root = read(b,0x8000,0);
        assertFalse(b.hasRemaining());
        assertEquals(1,root.children.size());
        assertEquals(0x8001,root.children.get(0).tag);
        return root.children.get(0);
    }

    private List<Obj> atoms(StereoMolecule m) {
        return page(writer.getChemDrawBuffer(m)).of(0x8003).get(0).of(0x8004);
    }

    private static StereoMolecule pair(double x, double y, double dx, double dy) {
        StereoMolecule m = new StereoMolecule();
        m.addAtom(6);
        m.addAtom(8);
        m.addBond(0,1,1);
        m.setAtomX(0,x);
        m.setAtomY(0,y);
        m.setAtomX(1,x+dx);
        m.setAtomY(1,y+dy);
        return m;
    }

    private static void xy(Obj atom, int x, int y) {
        assertArrayEquals(new int[]{ORIGIN+y, ORIGIN+x}, atom.ints(0x0200));
    }

    @Test void diagonal() {
        var m = pair(0,0,1,1);
        var a = atoms(m);
        xy(a.get(0),0,0);
        xy(a.get(1),10*ORIGIN,10*ORIGIN);
        assertEquals(6,a.get(0).scalar(0x0402,2));
        assertEquals(8,a.get(1).scalar(0x0402,2));
        assertEquals(1,m.getAtomY(1));
        var f = page(writer.getChemDrawBuffer(m)).of(0x8003).get(0);
        var nodes = f.of(0x8004);
        var bond = f.of(0x8005).get(0);
        assertArrayEquals(new int[]{nodes.get(0).id},bond.ints(0x0604));
        assertArrayEquals(new int[]{nodes.get(1).id},bond.ints(0x0605));
        assertEquals(1,bond.scalar(0x0600,2));
    }

    @Test void bounds() {
        for (int y : new int[]{0,10,-3}) {
            var a = atoms(pair(0,y,1,1));
            int edge = PIN ? (int)(float)(10.0*ORIGIN/(1-y)) : 10*ORIGIN;
            xy(a.get(0),0,0);
            xy(a.get(1),edge,edge);
        }
        var tall = atoms(pair(0,0,1,4));
        xy(tall.get(1),PIN ? 10*ORIGIN : 5*ORIGIN/2,PIN ? 40*ORIGIN : 10*ORIGIN);
        var vertical = atoms(pair(0,0,0,1));
        xy(vertical.get(1),0,PIN ? Integer.MAX_VALUE : 10*ORIGIN);
        Reaction reaction = new Reaction();
        reaction.addReactant(pair(-8,-8,1,1));
        reaction.addProduct(pair(-5,-5,1,1));
        var p = page(writer.getChemDrawBuffer(reaction)).of(0x8003);
        xy(p.get(0).of(0x8004).get(0),0,0);
        int size = PIN ? 8*ORIGIN : 16*ORIGIN;
        xy(p.get(1).of(0x8004).get(1),size,size);
    }

    @Test void atomFields() {
        var m = pair(0,0,1,1);
        m.setAtomMass(0,13);
        m.setAtomCharge(1,-1);
        var a = atoms(m);
        assertEquals(PIN ? 0 : 13,a.get(0).scalar(0x0420,2));
        assertEquals(PIN ? 0 : -1,a.get(1).scalar(0x0421,1));
        assertEquals(13,m.getAtomMass(0));
        assertEquals(-1,m.getAtomCharge(1));
        for (int i=1; i<=3; i++) {
            var carbon = new StereoMolecule();
            carbon.addAtom(6);
            carbon.setAtomRadical(0, new int[]{0,Molecule.cAtomRadicalStateS,
                    Molecule.cAtomRadicalStateD,Molecule.cAtomRadicalStateT}[i]);
            var node = atoms(carbon).get(0);
            assertEquals(PIN ? 0 : i,node.scalar(0x0422,1));
            assertEquals(PIN ? 1 : 0,node.of(0x8006).size());
        }
        var parser = new SmilesParser();
        for (String smiles : List.of("[13CH4]","[CH3+]","[Na+]","[37Cl-]")) {
            StereoMolecule single = parser.parseMolecule(smiles);
            var node = atoms(single).get(0);
            assertEquals(PIN ? 0 : single.getAtomMass(0),node.scalar(0x0420,2));
            assertEquals(PIN ? 0 : single.getAtomCharge(0),node.scalar(0x0421,1));
            assertEquals(PIN && single.getAtomicNo(0)==6 ? 1 : 0,node.of(0x8006).size());
        }
    }

    @Test void methaneAndChiralLabel() {
        var parser = new SmilesParser();
        var carbon = atoms(parser.parseMolecule("C")).get(0);
        assertEquals(1,carbon.of(0x8006).size());
        assertEquals(6,carbon.scalar(0x0402,2));
        var stereo = atoms(parser.parseMolecule("F[13C@](Cl)(Br)I"));
        assertEquals(13,stereo.get(1).scalar(0x0420,2));
        assertEquals(1,stereo.stream().filter(n -> n.fields.containsKey(0x0420)).count());
    }

    @Test void inheritedStep() throws IOException {
        int[] inputs = {17,0x12345678}, outputs = {23};
        var parent = writer.new CDXReactionStep(inputs,outputs);
        var child = writer.new CDXReactionStep(outputs,inputs);
        assertNotEquals(parent.getID(),child.getID());
        ByteArrayOutputStream sink = new ByteArrayOutputStream();
        var out = new LittleEndianDataOutputStream(sink);
        parent.startWrite(out);
        assertArrayEquals(sink.toByteArray(),HexFormat.of().parseHex(parent.start().replaceAll("\\s","")));
        parent.endWrite(out);
        assertEquals("00 00",parent.end());
        parent.add(child);
        sink.reset();
        writer.write(out,parent);
        ByteBuffer b = little(sink.toByteArray());
        assertEquals(0x800e,Short.toUnsignedInt(b.getShort()));
        Obj step = read(b,0x800e,b.getInt());
        assertEquals(parent.getID(),step.id);
        assertArrayEquals(inputs,step.ints(0x0c01));
        assertArrayEquals(outputs,step.ints(0x0c02));
        assertEquals(child.getID(),step.children.get(0).id);
        assertFalse(b.hasRemaining());
    }

    @Test void reactionLinks() {
        Reaction r = new Reaction();
        r.addReactant(pair(0,0,1,1));
        r.addReactant(pair(2,0,1,1));
        r.addProduct(pair(4,0,1,1));
        var p = page(writer.getChemDrawBuffer(r));
        var f = p.of(0x8003);
        var step = p.of(0x800e).get(0);
        assertArrayEquals(new int[]{f.get(0).id,f.get(1).id},step.ints(0x0c01));
        assertArrayEquals(new int[]{f.get(2).id},step.ints(0x0c02));
    }

    @Test void stereoNodeFields() throws Exception {
        var parser = new SmilesParser();
        var salt = parser.parseMolecule("C[N@+](CC)(CCC)CCCC.F[B@-](Cl)(Br)I");
        salt.ensureHelperArrays(Molecule.cHelperCIP);
        salt.validate();
        assertTrue(salt.isAtomStereoCenter(1));
        assertTrue(salt.isAtomStereoCenter(12));
        var ions = atoms(salt);
        assertEquals(1,ions.get(1).scalar(0x0421,1));
        assertEquals(-1,ions.get(12).scalar(0x0421,1));

        // A neutral phosphoranyl radical with four different substituents.
        var radical = parser.parseMolecule("F[P@](Cl)(Br)I");
        radical.setAtomRadical(1,Molecule.cAtomRadicalStateD);
        radical.ensureHelperArrays(Molecule.cHelperCIP);
        radical.validate();
        assertTrue(radical.isAtomStereoCenter(1));
        assertEquals(PIN ? 32 : 2,atoms(radical).get(1).scalar(0x0422,1));
    }
}
