import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class MmcifSuffixTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private void check(boolean uppercaseI) throws Exception {
    byte[] text = "data_TEST\n#\n_entry.id TEST\n#\n".getBytes(StandardCharsets.UTF_8);
    Path original = dir.resolve("original.cif.gz");
    try (var gzip = new GZIPOutputStream(Files.newOutputStream(original))) {
      gzip.write(text);
    }
    Locale base = Locale.getDefault(),
        format = Locale.getDefault(Locale.Category.FORMAT),
        display = Locale.getDefault(Locale.Category.DISPLAY);
    try {
      int i = 0;
      for (String suffix :
          uppercaseI
              ? List.of(".CIF.GZ", ".MMCIF.GZ", ".cIf.gz")
              : List.of(".cif.gz", ".mmcif.gz", ".cif.GZ", ".CIF")) {
        Path file = dir.resolve("case" + i++ + suffix);
        boolean plain = suffix.equals(".CIF");
        if (plain) Files.write(file, text);
        else Files.copy(original, file);
        assertArrayEquals(plain ? text : Files.readAllBytes(original), Files.readAllBytes(file));
        for (String tag : List.of("en-US", "tr-TR", "az-AZ", "de-DE", "en-US")) {
          Locale.setDefault(Locale.forLanguageTag(tag));
          boolean misses = PIN && uppercaseI && (tag.startsWith("tr") || tag.startsWith("az"));
          String expected = misses ? null : "TEST";
          assertEquals(expected, MMCIFParser.parse(file.toFile()).getID(), suffix + tag);
          assertEquals(expected, MMCIFParser.parse(file.toString()).getID(), suffix + tag);
        }
      }
    } finally {
      Locale.setDefault(base);
      Locale.setDefault(Locale.Category.FORMAT, format);
      Locale.setDefault(Locale.Category.DISPLAY, display);
    }
  }

  @Test
  void plainAndLowercase() throws Exception {
    check(false);
  }

  @Test
  void uppercaseSuffix() throws Exception {
    check(true);
  }
}
