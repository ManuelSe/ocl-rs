import static com.actelion.research.chem.IsotopeHelper.*;
import static com.actelion.research.chem.prediction.ParameterizedStringList.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.IsotopeHelper;
import com.actelion.research.chem.prediction.ParameterizedStringList;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.regex.Pattern;
import org.junit.jupiter.api.Test;

class LookupPanelTest {
  @Test
  void sourceToIsotopeIndex() throws Exception {
    var table =
        Path.of(
            "../../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsotopeHelper.java");
    var rows = Files.readAllLines(table);
    var group = Pattern.compile("//\\s*(\\d+)\\s*$");
    var entry = Pattern.compile("new Isotope\\((\\d+),\\s+([0-9.]+),\\s+([0-9.]+)\\)");
    int z = 0, index = 0, total = 0;
    int[] masses = {};
    for (String line : rows) {
      var row = entry.matcher(line);
      if (!row.find()) continue;
      var element = group.matcher(line);
      if (element.find()) {
        assertEquals(masses.length, index);
        z++;
        assertEquals(z, Integer.parseInt(element.group(1)));
        masses = getIsotopeList(z);
        index = 0;
      }
      int expected = z + Integer.parseInt(row.group(1));
      assertEquals(expected, masses[index]);
      if (index > 0) assertTrue(masses[index - 1] < expected);
      double mass = getAbsoluteMass(z, expected);
      assertEquals(Double.parseDouble(row.group(2)), mass);
      assertEquals(expected, Math.round(mass));
      double abundance = getNaturalPercentage(z, expected);
      assertEquals(Double.parseDouble(row.group(3)), abundance);
      assertTrue(0 <= abundance && abundance <= 100);
      index++;
      total++;
    }
    assertEquals(masses.length, index);
    assertEquals(109, z);
    assertEquals(2922, total);
  }

  @Test
  void lookupOwnershipAndMissingMass() {
    assertNotNull(new IsotopeHelper());
    for (int z = 1; z <= 109; z++) {
      int[] a = getIsotopeList(z);
      int[] b = getIsotopeList(z);
      assertNotSame(a, b);
      assertArrayEquals(a, b);
      for (int missing : new int[] {a[0] - 1, a[a.length - 1] + 1}) {
        assertTrue(Double.isNaN(getAbsoluteMass(z, missing)));
        assertTrue(Double.isNaN(getNaturalPercentage(z, missing)));
      }
      a[0] = -1;
      assertArrayEquals(b, getIsotopeList(z));
    }
    assertTrue(Double.isNaN(getAbsoluteMass(6, 999)));
    assertTrue(Double.isNaN(getNaturalPercentage(6, 999)));
    int populated = 0;
    for (int z = 1; z <= 109; z++) {
      double peak = 0;
      for (int mass : getIsotopeList(z)) peak = Math.max(peak, getNaturalPercentage(z, mass));
      if (peak > 0) {
        assertEquals(100.0, peak);
        populated++;
      }
    }
    assertEquals(83, populated);
    assertEquals(12.0, getAbsoluteMass(6, 12));
    assertEquals(100.0, getNaturalPercentage(6, 12));
    assertTrue(getNaturalPercentage(6, 13) > 0);
    assertEquals(0.0, getNaturalPercentage(6, 14));
    assertArrayEquals(new int[] {1, 2, 3, 4, 5, 6}, getIsotopeList(1));
  }

  @Test
  void orderedPredictionDetails() {
    assertEquals(1, cStringTypeIDCode);
    assertEquals(2, cStringTypeText);
    assertEquals(3, cStringTypeDouble);
    var list = new ParameterizedStringList();
    assertEquals(0, list.getSize());
    assertThrows(IndexOutOfBoundsException.class, () -> list.getStringAt(0));
    String[] content = {"Café π", "3.5", "eM@Hz@", "Café π", null, ""};
    int[] types = {
      cStringTypeText,
      cStringTypeDouble,
      cStringTypeIDCode,
      cStringTypeText,
      cStringTypeText,
      cStringTypeText
    };
    for (int i = 0; i < content.length; i++) {
      list.add(content[i], types[i]);
      assertEquals(i + 1, list.getSize());
      for (int j = 0; j <= i; j++) {
        assertEquals(content[j], list.getStringAt(j));
        assertEquals(types[j], list.getStringTypeAt(j));
      }
    }
    // Characterize opaque stored tags outside the documented constants.
    for (int tag : new int[] {4, -1}) {
      list.add("opaque", tag);
      assertEquals(tag, list.getStringTypeAt(list.getSize() - 1));
    }
    assertThrows(IndexOutOfBoundsException.class, () -> list.getStringTypeAt(-1));
    assertThrows(IndexOutOfBoundsException.class, () -> list.getStringTypeAt(list.getSize()));
    assertEquals(0, new ParameterizedStringList().getSize());
  }
}
