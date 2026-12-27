import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.properties.complexity.ModelExhaustiveStatistics;
import com.actelion.research.chem.properties.complexity.ResultFragmentsStatistic;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.w3c.dom.*;
import static org.junit.jupiter.api.Assertions.*;

class FragmentReportTest {
    private static final boolean PIN = true;

    private static ResultFragmentsStatistic chain() {
        // C-C-C-O gives CC and CO, CCC and CCO, then CCCO.
        var result = new ResultFragmentsStatistic(new SmilesParser().parseMolecule("CCCO"),
                new ArrayList<>(List.of(new ModelExhaustiveStatistics(1,3,2,1.0/3),
                        new ModelExhaustiveStatistics(2,2,2,2.0/3),
                        new ModelExhaustiveStatistics(3,1,1,1))));
        result.setName("chain & α");
        return result;
    }

    @Test
    void columns() {
        String[] table = ModelExhaustiveStatistics.toString(chain()).split("\n");
        assertEquals(PIN ? "Num bonds\tFragments\tUnique\tSum isomorphs\tRatio coverage by isomorph all"
                + "\tRatio coverage by isomorph max freq idcode\tln(unique)"
                : "Num bonds\tFragments\tUnique\tRatio of covered bonds\tln(unique)", table[0]);
        for (int i = 1; i <= 3; i++)
            assertEquals(PIN ? 2 : 0,
                    table[0].split("\t",-1).length - table[i].split("\t",-1).length);
    }

    @Test
    void numbers() {
        var r = chain();
        String text = ModelExhaustiveStatistics.toString(r);
        assertEquals("Name chain & α\nAtoms 4, bonds 3.\n" + text, r.toString());
        assertEquals("1\t3\t2\t0.333\t0.693\n2\t2\t2\t0.667\t0.693\n3\t1\t1\t1.000\t0.000\n"
                + "Sum frags = 6\tsum distinct 5\nBonds quarter 0\nBonds 1\tBonds 2\tSlope\n"
                + "1\t2\t0.000\n2\t3\t-0.693\n",text.substring(text.indexOf('\n')+1));
    }

    @Test
    void xml() throws Exception {
        Document doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().newDocument();
        var result = chain();
        Element root = result.getXMLElement(doc);
        assertEquals("ResultFragmentsStatistic", root.getTagName());
        assertEquals(result.getName(), root.getAttribute("Name"));
        assertEquals(result.getMol().getIDCode(), root.getAttribute("IdCode"));
        var records = root.getElementsByTagName("ModelExhaustiveStatistics");
        assertEquals(3, records.getLength());
        var first = (Element)records.item(0);
        assertEquals("0.3333", first.getAttribute("ratioCoveredBonds"));
        assertEquals("2", first.getAttribute("numUniqueFrags"));
        assertEquals("3", first.getAttribute("numFragments"));
        assertEquals("1", first.getAttribute("numBondsFragment"));
        var copy = ResultFragmentsStatistic.readXMLElement(root);
        assertEquals(result.getName(), copy.getName());
        assertEquals(result.getMol().getIDCode(), copy.getMol().getIDCode());
        assertNotSame(result.getMol(), copy.getMol());
        var saved = copy.getExhaustiveStatistics();
        assertEquals(3, saved.size());
        assertArrayEquals(new double[]{.3333,.6667,1},
                saved.stream().mapToDouble(ModelExhaustiveStatistics::getRatioCoveredBonds).toArray());
        assertEquals(ModelExhaustiveStatistics.toString(result), ModelExhaustiveStatistics.toString(copy));
        first.setAttribute("numUniqueFrags", "1");
        var edited = ModelExhaustiveStatistics.readXMLElement(first);
        assertEquals(1, edited.getUnique());
        edited.setFragments(7);
        edited.setUnique(4);
        assertEquals(7, edited.getFragments());
        assertEquals(4, edited.getUnique());
        assertTrue(edited.toString().contains("unique=4"));
        assertEquals(2, saved.get(0).getUnique());
        first.setAttribute("numFragments", "2.5");
        assertThrows(NumberFormatException.class, () -> ResultFragmentsStatistic.readXMLElement(root));
    }
}
