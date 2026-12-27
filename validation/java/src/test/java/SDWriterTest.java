import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SDWriterTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static StereoMolecule pair(String title) {
    StereoMolecule m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0,1,Molecule.cBondTypeDouble);
    m.setAtomX(1,1.25);
    m.setAtomMass(0,13);
    m.setName(title);
    return m;
  }

  private static String record(String title, boolean v3, Map<String,String> fields)
      throws IOException {
    var s = new StringWriter();
    try (var w = new SDFileWriter(s,v3)) {
      w.writeMolecule(pair(title),fields);
    }
    return s.toString();
  }

  private static SDFileParser read(String text, String... names) {
    var p = new SDFileParser(new StringReader(text),names);
    assertTrue(p.next());
    return p;
  }

  private static void contents(SDFileParser p, String name) {
    var m = p.getMolecule();
    assertNotNull(m);
    assertEquals(name,m.getName());
    assertEquals(2,m.getAllAtoms());
    assertEquals(1,m.getAllBonds());
    assertEquals(6,m.getAtomicNo(0));
    assertEquals(13,m.getAtomMass(0));
    assertEquals(8,m.getAtomicNo(1));
    assertEquals(2,m.getBondOrder(0));
  }

  @Test
  void stream() throws Exception {
    var s = new StringWriter();
    var w = new SDFileWriter(s);
    var fields = new LinkedHashMap<String,String>();
    fields.put("Z","α\nβ");
    fields.put("A","002");
    fields.put("blank",null);
    w.writeMolecule(pair("first"),fields);
    w.flush();
    assertTrue(s.toString().endsWith("M  END\n>  <Z>\nα\nβ\n\n>  <A>\n002\n\n>  <blank>\n\n$$$$\n"));
    w.writeMolecule(pair("second"));
    w.close();
    w.close();
    w.flush();
    String text = s.toString();
    assertThrows(IOException.class, () -> w.writeMolecule(pair("third")));
    assertEquals(text,s.toString());
    assertEquals(2,text.lines().filter(l -> l.contains("V2000")).count());
    assertEquals(2,text.lines().filter("$$$$"::equals).count());
    var p = read(text,"A","Z","blank");
    contents(p,"first");
    assertEquals("002",p.getFieldData(0));
    assertEquals("α\nβ",p.getFieldData(1));
    assertNull(p.getFieldData(2));
    assertTrue(p.next());
    contents(p,"second");
    assertNull(p.getFieldData(0));
    assertFalse(p.next());
  }

  @Test
  void formats() throws Exception {
    for (boolean v3 : new boolean[]{false,true}) {
      var out = new ByteArrayOutputStream();
      var map = Map.of("note","éλ");
      try (var w = v3 ? new SDFileWriter(out,true) : new SDFileWriter(out)) {
        w.writeMolecule(pair("sample"), map);
      }
      var text = record("sample",v3,map);
      assertArrayEquals(text.getBytes(UTF_8),out.toByteArray());
      assertTrue(text.lines().skip(3).findFirst().orElseThrow().endsWith(v3 ? "V3000" : "V2000"));
      var p = read(text,"note");
      contents(p,"sample");
      assertEquals("éλ",p.getFieldData(0));
      assertFalse(p.next());
    }
  }

  @Test
  void archives() throws Exception {
    for (boolean file : new boolean[]{false,true})
      for (boolean v3 : new boolean[]{false,true})
        for (String suffix : List.of(".sdf",".sdf.gz",".sdf.GZ")) {
          var path = dir.resolve("m"+suffix);
          try (var w = file ? (v3 ? new SDFileWriter(path.toFile(),true) : new SDFileWriter(path.toFile()))
                            : (v3 ? new SDFileWriter(path.toString(),true) : new SDFileWriter(path.toString()))) {
            w.writeMolecule(pair("test"));
          }
          try (InputStream in = suffix.equals(".sdf") ? Files.newInputStream(path)
              : new GZIPInputStream(Files.newInputStream(path))) {
            contents(read(new String(in.readAllBytes(),UTF_8)),"test");
          }
        }
    assertThrows(IOException.class, () -> new SDFileWriter(dir.toFile()));
  }

  @Test
  void writeError() {
    var sink = new Writer() {
      public void write(char[] c, int off, int count) throws IOException { throw new IOException("full"); }
      public void flush() {}
      public void close() {}
    };
    var err = assertThrows(IOException.class, () -> {
      try (var w = new SDFileWriter(new BufferedWriter(sink,2))) {
        w.writeMolecule(pair("test"));
      }
    });
    assertEquals("full",err.getMessage());
  }

  @Test
  void headerText() throws Exception {
    for (boolean v3 : new boolean[]{false,true}) {
      String t = ">  <title>";
      var s = record(t,v3,Map.of("ID","002"));
      assertTrue(s.startsWith(t+"\n"));
      var p = read(s,"ID");
      if (PIN) assertEquals("M  END\n",p.getNextMolFile());
      else contents(p,t);
      var scan = new SDFileParser(new StringReader(s));
      assertArrayEquals(PIN ? new String[]{"title","ID"} : new String[]{"ID"},scan.getFieldNames());
      assertEquals("002",p.getFieldData(0));
    }
  }

  @Test
  void headerControls() throws Exception {
    for (boolean v3 : new boolean[]{false,true}) {
      String s = record("name",v3,Map.of("ID","002"));
      for (String end : List.of("M  END\n","")) {
        var p = read(s.replace("M  END\n",end),"ID");
        contents(p,"name");
        assertEquals("002",p.getFieldData(0));
      }
    }
  }

  @Test
  void projectedValues() throws Exception {
    var fields = new LinkedHashMap<String,String>();
    fields.put("notes","first\n>  <extra>\ncontinued\n>  <ID>\nwrong");
    fields.put("ID","right");
    for (boolean v3 : new boolean[]{false,true}) {
      var s = record("plain",v3,fields);
      var full = read(s,"notes","ID");
      assertEquals(fields.get("notes"),full.getFieldData(0));
      assertEquals("right",full.getFieldData(1));
      var p = read(s,"ID");
      assertEquals(PIN ? "wrong\nright" : "right",p.getFieldData(0));
      var scan = new SDFileParser(new StringReader(s));
      assertArrayEquals(PIN ? new String[]{"notes","extra","ID"} : new String[]{"notes","ID"},scan.getFieldNames());
    }
  }

  @Test
  void dataControls() throws Exception {
    String s = record("a",false,Map.of("notes","one\ntwo"))+record("b",true,Map.of("ID","second"));
    for (String nl : List.of("\r","\n","\r\n")) {
      var text = s.replace("\n",nl);
      var scan = new SDFileParser(new StringReader(text));
      assertArrayEquals(new String[]{"notes","ID"},scan.getFieldNames(Integer.MAX_VALUE));
      assertEquals(2,scan.getRowCount());
      var p = read(text,"ID");
      assertNull(p.getFieldData(0));
      assertTrue(p.next());
      assertEquals("second",p.getFieldData(0));
    }
  }
}
