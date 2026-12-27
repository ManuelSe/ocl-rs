import static org.junit.jupiter.api.Assertions.*;
import com.actelion.research.chem.*;
import com.actelion.research.chem.mmp.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MmpServiceTest {
    private static final boolean PIN = true;
    private static String id(String s) {
        return new SmilesParser().parseMolecule(s).getIDCode();
    }

    private static String group(String atoms) {
        StereoMolecule m = new SmilesParser().parseMolecule(atoms);
        int attachment = m.addAtom(142);
        m.setAtomCustomLabel(attachment,"#");
        m.addBond(0,attachment,1);
        return new Canonizer(m,Canonizer.ENCODE_ATOM_CUSTOM_LABELS).getIDCode();
    }

    private static final String KEY=group("CCCC"), FROM=group("O"), TO=group("Cl");
    private static final String FIRST=id("CCCCO"), SECOND=id("CCCCCl");
    private static final String[] KEYS={KEY};
    private static void block(StringBuilder t, String name, String header, String rows) {
        t.append("<"+name+">\n<column properties>\n");
        for (String col : header.split("\t")) {
            t.append("<columnName=\""+col+"\""+(col.equals("B") ?
                    " percentile5=\"1.0\" percentile95=\"9.0\" longName=\"Beta\" category=\"Model\"" : "")+">\n");
            if (col.equals("idcoordinates2D"))
                t.append("<columnProperty=\"specialType\tidcoordinates2D\">\n<columnProperty=\"parent\tmolecule\">\n");
            if (col.equals("molecule") || col.equals("fragmentID") || col.startsWith("fragmentFP"))
                t.append("<columnProperty=\"specialType\tidcode\">\n");
        }
        t.append("</column properties>\n"+header+"\n"+rows+"</"+name+">\n");
    }

    private static BufferedReader file(String name,boolean full) {
        StringBuilder t = new StringBuilder("""
                <matchedmolecularpairs-fileinfo>
                <version="1.1">
                <dataset="%s">
                <date="2026-01-01">
                <moleculesrowcount=3>
                <mmpuniquefragmentsrowcount=3>
                <mmpfragmentsrowcount=2>
                <mmprowcount=1>
                <keysminatoms="4">
                </matchedmolecularpairs-fileinfo>
                """.formatted(name));
        block(t,"molecules","moleculeIndex\tidcoordinates2D\tmolecule\tmoleculeName\tA\tB",
              "0\t\t"+FIRST+"\talcohol\t1\t2\n0\t\t"+FIRST+"\talias\t3\t4\n1\t\t"+SECOND+"\tchloride\t5\t9\n");
        if (full) {
            int i=t.indexOf("<columnName=\"A\">");
            t.insert(i+15," longName=\"Alpha\"");
        }
        StringBuilder fragments = new StringBuilder();
        for (String id : List.of(KEY,FROM,TO))
            fragments.append(id).append(id.equals(KEY) ? "\t4" : "\t1").append(("\t"+id).repeat(5)).append("\n");
        block(t,"mmpUniqueFragments","fragmentID\tfragmentAtoms\tfragmentFP1\tfragmentFP2\tfragmentFP3\tfragmentFP4\tfragmentFP5",fragments.toString());
        block(t,"mmpFragments","key1FragmentIndex\tkey2FragmentIndex\tvalueFragmentIndex\tcutType\tmoleculeIndex",
              "0\t\t1\t1\t0\n0\t\t2\t1\t1\n");
        block(t,"matchedMolecularPairs","value1FragmentIndex\tvalue1Atoms\tvalue2FragmentIndex\tvalue2Atoms\tcutType\tnumberOfExamples\texamples",
              "1\t1\t2\t1\t1\t1\t0,1\n");
        return new BufferedReader(new StringReader(t.toString()));
    }

    private static MMPServices service(boolean full) throws Exception {
        var s = new MMPServices();
        assertEquals("series",s.readMMPFile(file("series",full),false));
        return s;
    }

    @Test void series() throws Exception {
        var s=service(true);
        assertEquals(List.of("A","B"),s.getDataFields("series"));
        assertEquals(List.of("Alpha","Beta"),s.getLongDataFields("series"));
        assertEquals(List.of("Other","Model"),s.getCategoryNames("series"));
        assertEquals(Arrays.asList(null,"1.0"),s.getPercentiles5("series"));
        assertEquals(Arrays.asList(null,"9.0"),s.getPercentiles95("series"));
        assertEquals(FIRST+"\t",s.getIDCodeFromMolName("series","alias"));
        assertEquals(SECOND+"\t",s.getIDCodeFromMolName("series","chloride"));
        assertEquals(2,s.getChemicalSpaceSize("series",KEY));
        assertEquals(2,s.getChemicalSpaceSize("series",KEYS));
        assertEquals(1,s.getChemicalSpaceSize("series",FROM));
        assertEquals(0,s.getChemicalSpaceSize("series","missing"));
        var space=s.getChemicalSpace("series",KEYS,null,"Beta");
        assertEquals(3,space.size());
        assertEquals(Set.of(FIRST+"\t\talcohol\t2",FIRST+"\t\talias\t4",SECOND+"\t\tchloride\t9"),new HashSet<>(space));
        assertEquals(1,s.getTransformationsSize("series",FROM,0,0));
        assertEquals(0,s.getTransformationsSize("series",FROM,1,2));
        var table=s.getTransformationsTable("series",KEYS,FROM,0,0);
        assertEquals(1,table.size());
        assertArrayEquals(new String[]{FROM,TO,"1","1"},table.get(0));
    }

    private static MMPServices substitute(String before, String after) throws Exception {
        var s = new MMPServices();
        String text = String.join("\n",file("series",true).lines().toList());
        assertTrue(text.contains(before));
        s.readMMPFile(new BufferedReader(new StringReader(text.replace(before,after))),false);
        return s;
    }

    private static String[] row(String text,int n) {
        String part=text.split("</column properties>\n")[1].split("<datawarrior properties>")[0];
        return part.split("\n")[n].split("\t",-1);
    }

    private static String summary(MMPServices s,List<String> props) {
        return s.getTransformationsDWAR("series",FIRST,KEYS,FROM,0,0,0,props);
    }
    private static String pairs(MMPServices s,List<String> props) {
        return s.getMMPsDWAR("series",FIRST,KEYS,FROM,TO,0,props);
    }
    private static String json(MMPServices s) {
        return s.getTransformationsJSON("series",FIRST,KEYS,FROM,0,0,"results");
    }

    @Test void metadata() throws Exception {
        var s = service(false);
        assertEquals(List.of("A","Beta"),s.getLongDataFields("series"));
        var names=new ArrayList<>(List.of("missing","series"));
        String[] data=s.getDatasetInformations(names).split("\t");
        assertArrayEquals(new String[]{"series","2","2026-01-01"},Arrays.copyOf(data,3));
        assertTrue(Set.of("alcohol","alias","chloride").contains(data[3]));
        s.readMMPFile(file("other",false),false);
        s.readMMPFile(file("series",true),false);
        assertEquals(List.of("A","Beta"),s.getLongDataFields("other"));
        assertEquals(List.of("Alpha","Beta"),s.getLongDataFields("series"));
        var reader = new MMPReader(file("series",true),false);
        assertEquals(0,reader.fragmentToFragmentIndex(KEY));
        assertNull(reader.fragmentToFragmentIndex("absent"));
        assertArrayEquals(new Integer[]{0,2,null},reader.fragmentToFragmentIndex(new String[]{KEY,TO,"absent"}));
        assertEquals(4,reader.fragmentToFragmentSize(KEY));
        assertEquals(2,reader.getChemicalSpaceSize(KEY));
    }

    @Test void absentDataset() throws Exception {
        var s=new MMPServices();
        assertEquals(-1,s.getChemicalSpaceSize("x",KEY));
        assertEquals(-1,s.getChemicalSpaceSize("x",KEYS));
        assertNull(s.getChemicalSpace("x",KEYS,null,"A"));
        assertNull(s.getChemicalSpaceDWAR("x",FIRST,KEYS,"A"));
        assertEquals(-1,s.getTransformationsSize("x",FROM,0,1));
        assertNull(s.getTransformationsTable("x",KEYS,FROM,0,1));
        assertNull(summary(s,List.of()));
        assertNull(pairs(s,List.of()));
        assertNull(json(s));
        assertNull(s.getIDCodeFromMolName("x","alcohol"));
        assertNull(s.getDataFields("x"));
        assertNull(s.getLongDataFields("x"));
        assertNull(s.getCategoryNames("x"));
        assertNull(s.getPercentiles5("x"));
        assertNull(s.getPercentiles95("x"));
    }

    @Test void validExports() throws Exception {
        var s=service(true);
        var props=List.of("A","Beta");
        String[] pair=row(pairs(s,props),1);
        assertEquals(FIRST,pair[1]);
        assertEquals(SECOND,pair[3]);
        assertArrayEquals(new String[]{"1","5","4","2","9","7"},Arrays.copyOfRange(pair,8,14));
        String[] transform=row(summary(s,props),1);
        assertEquals(SECOND,transform[3]);
        assertArrayEquals(new String[]{"3","","1","6","","1"},Arrays.copyOfRange(transform,8,14));
        assertEquals("B",row(s.getChemicalSpaceDWAR("series",FIRST,KEYS,"Beta"),0)[3]);
        assertTrue(json(s).contains("\"compounds\": [[\"alcohol\", \"chloride\"]]"));
        assertTrue(json(s).contains("\"average\": 6,"));
    }

    @Test void shortNameOnly() throws Exception {
        var s=service(false);
        var fields=List.of("B");
        if (PIN) {
            assertThrows(NullPointerException.class,() -> s.getChemicalSpace("series",KEYS,null,"B"));
            assertThrows(NullPointerException.class,() -> s.getChemicalSpaceDWAR("series",FIRST,KEYS,"Beta"));
            assertThrows(NullPointerException.class,() -> pairs(s,fields));
            assertThrows(NullPointerException.class,() -> summary(s,fields));
        } else {
            assertEquals(3,s.getChemicalSpace("series",KEYS,null,"B").size());
            assertEquals("B",row(s.getChemicalSpaceDWAR("series",FIRST,KEYS,"Beta"),0)[3]);
            assertEquals("7",row(pairs(s,fields),1)[10]);
            assertEquals("6",row(summary(s,fields),1)[8]);
        }
    }

    @Test void targetName() throws Exception {
        var s=service(true);
        String[] values=row(summary(s,List.of("A")),1);
        assertEquals(SECOND,values[3]);
        assertEquals(PIN ? "alcohol" : "chloride",values[5]);
        assertEquals(SECOND+"\t",s.getIDCodeFromMolName("series","chloride"));
    }

    @Test void absentProperty() throws Exception {
        var s=service(true);
        var fields=List.of("A","missing","B");
        for (String text : List.of(summary(s,fields),pairs(s,fields))) {
            assertEquals(PIN ? 17 : 14,row(text,0).length);
            assertEquals(14,row(text,1).length);
            assertEquals(PIN,row(text,0)[11].startsWith("missing"));
        }
        String space=s.getChemicalSpaceDWAR("series",FIRST,KEYS,"missing");
        assertEquals(PIN ? 4 : 3,row(space,0).length);
        assertEquals(3,row(space,1).length);
    }

    @Test void jsonName() throws Exception {
        for (String name : List.of("A\"B","A\\B","A\bB","A\fB","A"+(char)3+"B")) {
            String escaped=name.replace("\\","\\\\").replace("\"","\\\"").replace("\b","\\b")
                    .replace("\f","\\f").replace(""+(char)3,"\\u0003");
            assertTrue(json(substitute("alcohol",name)).contains("\"compounds\": [[\""+(PIN?name:escaped)+"\","));
        }
    }

    @Test void jsonLocale() throws Exception {
        var s=substitute("chloride\t5","chloride\t5.5");
        Locale old = Locale.getDefault(Locale.Category.FORMAT);
        try {
            for (Locale locale : List.of(Locale.US,Locale.GERMANY)) {
                Locale.setDefault(Locale.Category.FORMAT,locale);
                String text=json(s);
                String dot=PIN && locale.equals(Locale.GERMANY) ? "," : ".";
                assertTrue(text.contains("\"average\": 3"+dot+"5,"));
                assertTrue(text.contains("\"data\": [[1, 5"+dot+"5]]"));
            }
        } finally {
            Locale.setDefault(Locale.Category.FORMAT,old);
        }
    }
}
