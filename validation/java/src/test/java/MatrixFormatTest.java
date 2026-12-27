import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import java.io.*;
import java.nio.file.*;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MatrixFormatTest {
  private static final boolean PIN = true;

  private static Matrix m() {
    return new Matrix(new int[][]{{1,2,3},{4,5,6}});
  }

  @Test void wholeTable() {
    Matrix a=m();
    assertEquals("1.0\t2.0\t3.0\n4.0\t5.0\t6.0",a.toString());
    assertEquals(a.toString(),a.toString(1));
    assertEquals(" 1\t 2\t 3\n 4\t 5\t 6",a.toString(0,2));
    assertEquals(" \t0\t1\t2\n0\t1\t2\t3\n1\t4\t5\t6",a.toStringRowColNumbers(0,1));
    assertEquals("4\t5\t6",a.toStringRow(1,0));
    String decimal=DecimalFormatSymbols.getInstance().getDecimalSeparator()+"0";
    assertEquals("0|1!|2!|3!\n1|4!|5!|6!".replace("!",decimal),a.toStringRowNumber(1,"|"));
    a.set(0,1,0);
    assertEquals("101\n111",a.toStringBinary());
  }

  @Test void window() {
    Matrix a=m();
    for (int r=1;r<=a.rows();r++) {
      for (int c=1;c<=a.cols();c++) {
        Matrix selected=a.getSubMatrix(0,r-1,0,c-1);
        String actual=a.toString(r,c,0,1);
        String indexed=a.toStringRowColNumbers(r,c,0,1);
        String plain=selected.toString(0,1);
        String numbered=selected.toStringRowColNumbers(0,1);
        if (PIN) {
          if (c<a.cols()) {
            plain=plain.replace("\n","\t\n")+"\t";
            numbered=numbered.replace("\n","\t\n")+"\t";
          }
          if (r<a.rows()) {
            plain+="\n";
            numbered+="\n";
          }
        }
        assertEquals(plain,actual);
        assertEquals(numbered,indexed);
      }
    }
  }

  @Test void tagCounts() {
    assertThrows(RuntimeException.class,()->m().toStringWithRowTags(List.of("A"),Matrix.format(0),"|"));
    assertThrows(RuntimeException.class,()->m().toStringWithColTags(List.of("A"),Matrix.format(0),"|"));
  }

  @Test void rowTags() {
    var nf=Matrix.format(0);
    var tags=List.of("A","BB");
    if (PIN) {
      assertThrows(IndexOutOfBoundsException.class,()->m().toStringWithRowTags(tags,nf,"|"));
      assertThrows(ArrayIndexOutOfBoundsException.class,()->m().getTranspose().toStringWithRowTags(
          List.of("A","B","C"),nf,"|"));
    } else {
      assertEquals("A |1|2|3\nBB|4|5|6\n",m().toStringWithRowTags(tags,nf,"|"));
      assertEquals("A|1|4\nB|2|5\nC|3|6\n",
          m().getTranspose().toStringWithRowTags(List.of("A","B","C"),nf,"|"));
    }
  }

  @Test void columnTags() {
    var tags=List.of("A","BB","C");
    String old="A BB C \n1 2  3 \n4 5  6 \n";
    var nf=Matrix.format(0);
    assertEquals(PIN ? old : "A|BB|C\n1|2 |3\n4|5 |6\n",m().toStringWithColTags(tags,nf,"|"));
    assertEquals(PIN ? old : "A BB C\n1 2  3\n4 5  6\n",m().toStringWithColTags(tags,nf," "));
  }

  @Test void delimiters() {
    String col=Matrix.OUT_SEPARATOR_COL,row=Matrix.OUT_SEPARATOR_ROW;
    try {
      Matrix.setSeparatorCol("|");
      Matrix.setSeparatorRow(";");
      assertEquals("1|2|3;4|5|6",m().toString(0));
      assertEquals("1|2|3;4|5|6",new String(Base64.getDecoder().decode(m().writeAsLineBase64Encoded())));
      var bytes=new ByteArrayOutputStream();
      m().write(bytes);
      assertEquals("1|2|3;4|5|6",bytes.toString());
      bytes.reset();
      m().write(bytes,Matrix.format(1));
      assertEquals("1.0|2.0|3.0;4.0|5.0|6.0",bytes.toString());
    } finally {
      Matrix.setSeparatorCol(col);
      Matrix.setSeparatorRow(row);
    }
  }

  @TempDir Path dir;

  @Test void files() throws Exception {
    Path out=dir.resolve("values");
    Matrix a=m();
    String expected=a.toString(0);
    a.write(out.toString());
    assertEquals(expected,Files.readString(out));
    a.write(out.toString(),true);
    assertEquals(expected+expected,Files.readString(out));
    a.write(out.toFile());
    assertEquals(expected,Files.readString(out));
    a.write(out.toString(),false,1);
    char decimal=DecimalFormatSymbols.getInstance().getDecimalSeparator();
    String precise=a.toString(1).replace('.',decimal);
    assertEquals(precise,Files.readString(out));
    a.write(out.toFile(),true,1);
    assertEquals(precise+precise,Files.readString(out));
    a.write(out.toFile(),Matrix.format(2),false);
    assertEquals(a.toString(2),Files.readString(out));
    a.write(out.toString(),false,1,4);
    assertEquals(" 1.0\t 2.0\t 3.0\t\n 4.0\t 5.0\t 6.0\t",Files.readString(out));
    a.set(0,0,-0.0);
    a.set(0,1,Math.PI);
    a.writeSerialized(out.toFile());
    Matrix copy=Matrix.readSerialized(out.toFile());
    assertArrayEquals(a.toArray(),copy.toArray());
    copy.set(0);
    assertEquals(Math.PI,a.get(0,1));
  }
}
