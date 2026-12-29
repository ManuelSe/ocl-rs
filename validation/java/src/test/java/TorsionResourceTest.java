import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.conf.TorsionDB;
import java.io.*;
import java.lang.reflect.*;
import java.net.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TorsionResourceTest {
  private static final boolean PIN = true;
  private static final int A = TorsionDB.MODE_ANGLES, B = TorsionDB.MODE_BINS;
  private static final String ID = "gGQHH@aJnZBACiAs_XIw^`>";
  @TempDir Path dir;

  void write(String name, String data) throws IOException {
    Files.writeString(dir.resolve("torsion" + name + ".txt"), data + "\n");
  }

  static URL origin(Class<?> c) {
    return c.getProtectionDomain().getCodeSource().getLocation();
  }

  class Tables extends URLClassLoader {
    final Class<?> db;

    Tables() throws Exception {
      super(
          new URL[] {origin(TorsionDB.class), origin(Molecule.class)},
          ClassLoader.getPlatformClassLoader());
      db = loadClass(TorsionDB.class.getName());
      db.getMethod("setResourcePath", String.class)
          .invoke(null, dir.toAbsolutePath() + File.separator);
    }

    void load(int mode, int span) throws Exception {
      db.getMethod("initialize", int.class, int.class).invoke(null, mode, span);
    }

    short[] angles() throws Exception {
      return (short[]) db.getMethod("getTorsions", String.class).invoke(null, ID);
    }

    byte[] bins() throws Exception {
      return (byte[]) db.getMethod("getTorsionBinCounts", String.class).invoke(null, ID);
    }
  }

  void prepare() throws IOException {
    write("ID", checkedID());
    write("Angle", "30,150");
    write("Frequency", "27,73");
    write("Range", "19-41,130-170");
    var bins = new StringJoiner(",");
    for (int i = 0; i < 72; i++) bins.add("" + (i + 1));
    write("Bins", bins.toString());
  }

  @Test
  void external() throws Exception {
    prepare();
    for (int first : new int[] {A, B, A | B}) {
      try (var t = new Tables()) {
        t.load(first, 0);
        t.load(A | B, 0);
        assertArrayEquals(new short[] {30, 150}, t.angles());
        assertArrayEquals(
            new short[] {27, 73},
            (short[]) t.db.getMethod("getTorsionFrequencies", String.class).invoke(null, ID));
        var ranges = (short[][]) t.db.getMethod("getTorsionRanges", String.class).invoke(null, ID);
        assertArrayEquals(new short[] {19, 41}, ranges[0]);
        assertArrayEquals(new short[] {130, 170}, ranges[1]);
        var b = t.bins();
        assertEquals(72, b.length);
        for (int i = 0; i < 72; i++) assertEquals(i + 1, b[i]);
      }
    }
  }

  @Test
  void brokenRow() throws Exception {
    prepare();
    write("ID", ID + "\nsecond>");
    write("Angle", "30,150\ninvalid");
    try (var t = new Tables()) {
      var e = assertThrows(InvocationTargetException.class, () -> t.load(A, 0));
      assertInstanceOf(NumberFormatException.class, e.getCause());
      if (PIN) assertArrayEquals(new short[] {30, 150}, t.angles());
      else assertNull(t.angles());
      prepare();
      write("Angle", "35,155");
      t.load(A, 0);
      assertArrayEquals(PIN ? new short[] {30, 150} : new short[] {35, 155}, t.angles());
    }
  }

  @Test
  void binsSurvive() throws Exception {
    prepare();
    try (var t = new Tables()) {
      t.load(B, 0);
      var saved = t.bins().clone();
      write("Angle", "bad");
      assertInstanceOf(
          NumberFormatException.class,
          assertThrows(InvocationTargetException.class, () -> t.load(A, 0)).getCause());
      assertArrayEquals(saved, t.bins());
      prepare();
      t.load(A, 0);
      assertArrayEquals(saved, t.bins());
      assertArrayEquals(PIN ? new short[1] : new short[] {30, 150}, t.angles());
    }
  }

  @Test
  void repeatedLoad() throws Exception {
    prepare();
    try (var t = new Tables()) {
      t.load(A, 0);
      write("Angle", "45,170");
      t.load(A, 0);
      t.load(B, 0);
      assertArrayEquals(new short[] {30, 150}, t.angles());
      assertEquals(72, t.bins().length);
    }
  }

  // This fixture supplies a full 360-degree table and needs no reflection.
  private static String checkedID() {
    assertEquals(ID, TorsionDB.normalizeID(ID));
    assertEquals(
        com.actelion.research.chem.conf.TorsionDetail.SYMMETRY_C1C1_OR_C1D1,
        TorsionDB.getSymmetryType(ID));
    return ID;
  }
}
