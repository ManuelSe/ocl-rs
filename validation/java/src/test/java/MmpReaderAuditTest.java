import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.mmp.MMPReader;
import java.io.BufferedReader;
import java.io.StringReader;
import java.util.List;
import org.junit.jupiter.api.Test;

class MmpReaderAuditTest {
  private static void read(List<String> names) throws Exception {
    String id = new SmilesParser().parseMolecule("CCCCC").getIDCode();
    var text = new StringBuilder("""
        <matchedmolecularpairs-fileinfo>
        <version="1.1">
        <dataset="series">
        <moleculesrowcount=2>
        <mmpuniquefragmentsrowcount=0>
        <mmpfragmentsrowcount=0>
        <mmprowcount=0>
        <keysminatoms="4">
        </matchedmolecularpairs-fileinfo>
        <molecules>
        <column properties>
        <columnName="moleculeIndex">
        <columnName="idcoordinates2D">
        <columnProperty="specialType\tidcoordinates2D">
        <columnProperty="parent\tmolecule">
        <columnName="molecule">
        <columnProperty="specialType\tidcode">
        <columnName="moleculeName">
        """);
    for (String field : names)
      text.append("<columnName=\"").append(field).append("\">\n");
    text.append("</column properties>\nmoleculeIndex\tidcoordinates2D\tmolecule\tmoleculeName");
    for (String field : names) text.append('\t').append(field);
    for (String alias : List.of("pentane", "n-pentane")) {
      text.append("\n0\t\t").append(id).append('\t').append(alias);
      for (String ignored : names) text.append(alias.equals("pentane") ? "\t1" : "\t");
    }
    text.append("\n</molecules>\n");
    var reader = new MMPReader(new BufferedReader(new StringReader(text.toString())), false);
    assertEquals(names, reader.getDataFields("fieldName"));
    assertEquals("series", reader.getWhat("datasetName"));
    assertEquals("1", reader.getWhat("numberOfMolecules"));
    assertEquals(id + "\t", reader.getIDCodeFromMolName("pentane"));
    assertEquals(id + "\t", reader.getIDCodeFromMolName("n-pentane"));
    assertNull(reader.getIDCodeFromMolName("hexane"));
  }

  @Test
  void propertyColumns() throws Exception {
    read(List.of("A"));
    read(List.of("A", "B", "C"));
  }

  @Test
  void noProperties() throws Exception {
    var ex = assertThrows(ArrayIndexOutOfBoundsException.class, () -> read(List.of()));
    assertEquals("readMolecules", ex.getStackTrace()[0].getMethodName());
  }
}
