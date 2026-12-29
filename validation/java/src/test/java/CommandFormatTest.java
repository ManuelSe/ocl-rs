import static com.actelion.research.util.TimeDelta.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.util.CommandLineParser;
import com.actelion.research.util.Formatter;
import com.actelion.research.util.Formatter.LocaleFormat;
import com.actelion.research.util.TimeDelta;
import java.io.File;
import java.nio.file.*;
import java.time.*;
import java.util.Date;
import java.util.List;
import java.util.Locale;
import java.util.TimeZone;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class CommandFormatTest {
  private static final boolean PIN = true;
  @TempDir Path temp;

  @Test
  void switches() {
    var p = new CommandLineParser(new String[] {"-h", "-flag", "-mode", "false", "-n", "4"});
    assertTrue(p.help());
    assertTrue(p.contains("-flag"));
    assertNull(p.get("-flag"));
    assertEquals(4, p.getNumArguments());
    assertTrue(p.checkCommandWithValue("-n"));
    assertThrows(RuntimeException.class, () -> p.checkCommandWithValue("-absent"));
    assertThrows(RuntimeException.class, () -> p.checkCommandWithValue("-flag"));
    assertTrue(p.getOrDefault("-flag", false));
    assertTrue(p.getOrDefault("-mode", false));
    assertFalse(p.getAsBoolean("-mode"));
    assertFalse(p.getOrDefault("-missing", false));
    assertTrue(p.getOrDefault("-missing", true));
    assertEquals("-flag\tnull\n-h\tnull\n-mode\tfalse\n-n\t4\n", p.toString());
    assertEquals(5, p.parse(new String[] {"-n", "7", "-note", "two words"}));
    assertEquals(7, p.getOrDefault("-n", 8));
    assertEquals(8, p.getOrDefault("-absent", 8));
    assertEquals("two words", p.getOrDefault("-note", "default"));
    assertEquals("default", p.getOrDefault("-missing", "default"));
    assertThrows(RuntimeException.class, () -> p.add("-n", "same"));
    assertThrows(RuntimeException.class, () -> new CommandLineParser(new String[] {"positional"}));
  }

  @Test
  void parameterLine() {
    var f =
        new CommandLineParser(
            "ThreshNodeSimilarity=0.625, SingleConfQuery=false, PPNodeMatchMode=2,"
                + " ThreshHistogramSimilarity=0.5",
            ",");
    assertEquals(4, f.getNumArguments());
    assertEquals(0.625, f.getAsDouble("ThreshNodeSimilarity"));
    assertEquals(2, f.getAsInt("PPNodeMatchMode"));
    assertFalse(f.getAsBoolean("SingleConfQuery"));
    assertEquals(0.5, f.getOrDefault("ThreshHistogramSimilarity", 1.25));
    assertEquals(1.25, f.getOrDefault("absent", 1.25));
    var p =
        new CommandLineParser(
            "name=\"two words\"; ids=5,2,-7; words=a, b,c ; count=4294967297", ";");
    assertEquals("two words", p.get("name"));
    assertArrayEquals(new int[] {5, 2, -7}, p.getAsIntegerArray("ids"));
    assertEquals(List.of("a", "b", "c"), p.getAsList("words"));
    assertArrayEquals(new String[] {"a", " b", "c"}, p.getAsStringArray("words"));
    assertEquals(4294967297L, p.getAsLong("count"));
    assertEquals(4294967297L, p.getOrDefault("count", 4L));
    assertEquals(4L, p.getOrDefault("missing", 4L));
    assertThrows(NumberFormatException.class, () -> p.getAsInt("count"));
    assertEquals(0, new CommandLineParser(null, ",").getNumArguments());
    assertEquals(0, new CommandLineParser("", ",").getNumArguments());
  }

  @Test
  void equalsInValue() {
    var p = new CommandLineParser("query=\"C=O\"; alkene=CC=CC; label=\"a=b=c\"; n=2", ";");
    assertEquals(4, p.getNumArguments());
    assertEquals(2, p.getAsInt("n"));
    assertEquals(PIN ? "C" : "C=O", p.get("query"));
    assertEquals(PIN ? "CC" : "CC=CC", p.get("alkene"));
    assertEquals(PIN ? "a" : "a=b=c", p.get("label"));
    var m = new SmilesParser().parseMolecule(p.get("query"));
    assertEquals(PIN ? 1 : 2, m.getAllAtoms());
    assertEquals(PIN ? 0 : 1, m.getAllBonds());
    if (!PIN) {
      assertEquals(8, m.getAtomicNo(1));
      assertEquals(2, m.getBondOrder(0));
    }
    var argv = new CommandLineParser(new String[] {"-query", "C=O"});
    assertEquals("C=O", argv.get("-query"));
    assertEquals("", new CommandLineParser("query=\"\"", ";").get("query"));
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> new CommandLineParser("query=", ";"));
    else assertEquals("", new CommandLineParser("query=", ";").get("query"));
  }

  @Test
  void paths() throws Exception {
    var file = Files.createFile(temp.resolve("small panel.smi")).toFile();
    File missing = temp.resolve("future").toFile();
    var p = new CommandLineParser();
    assertFalse(p.help());
    p.add("-w", temp.toString());
    p.add("-i", file.getPath());
    p.add("-o", missing.getPath());
    assertEquals(file, p.getAsFile("-i"));
    assertEquals(file, p.getFileOrDefault("-i", missing));
    assertSame(missing, p.getFileOrDefault("-x", missing));
    assertEquals(temp.toFile(), p.getAsDir("-w"));
    assertEquals(temp.toFile(), p.getAsDirOrDefault("-w", missing));
    assertSame(missing, p.getAsDirOrDefault("-x", missing));
    assertEquals(file, p.getAsDirOrFile("-i"));
    assertEquals(temp.toFile(), p.getAsDirOrFile("-w"));
    assertThrows(NotDirectoryException.class, () -> p.getAsDir("-i"));
    assertThrows(NotDirectoryException.class, () -> p.getAsDirOrFile("-o"));
    assertEquals(missing, p.getAsFile("-o"));
    assertFalse(missing.exists());
  }

  @Test
  void decimalPlaces() {
    Locale prior = Locale.getDefault(Locale.Category.FORMAT);
    try {
      for (Locale locale : List.of(Locale.US, Locale.GERMANY, Locale.forLanguageTag("tr-TR"))) {
        Locale.setDefault(Locale.Category.FORMAT, locale);
        assertEquals("3", Formatter.format0(2.5));
        assertEquals("-1.3", Formatter.format1(-1.25));
        assertEquals("0.13", Formatter.format2(.125));
        assertEquals("0.5", Formatter.formatMax2(.5));
        assertEquals("0.063", Formatter.format3(.0625));
        assertEquals("1.25", Formatter.formatMax3(1.25));
        assertEquals("1.5000", Formatter.format4(1.5));
        assertEquals("0.03125000", Formatter.format8(.03125));
        assertEquals("1.25E-1", Formatter.formatE(.125));
        assertEquals("1,234,567", Formatter.group(1234567));
        assertEquals("-4,294,967,296", Formatter.group(-4294967296L));
        assertEquals("2.500", Formatter.format(2.5));
        assertEquals("42", Formatter.format(42));
        assertEquals("NaN", Formatter.format3(Double.NaN));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, prior);
    }
    for (String value :
        List.of(
            Formatter.format(null),
            Formatter.format0(null),
            Formatter.format1(null),
            Formatter.format2(null),
            Formatter.format3(null),
            Formatter.format4(null),
            Formatter.format8(null),
            Formatter.formatE(null),
            Formatter.formatMax2(null),
            Formatter.formatMax3(null),
            Formatter.group((Long) null),
            Formatter.group((Integer) null))) assertEquals("", value);
  }

  private static void inUTC(Runnable checks) {
    var original = new Formatter().getLocaleFormat();
    var zone = TimeZone.getDefault();
    var locale = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
      TimeZone.setDefault(TimeZone.getTimeZone("UTC"));
      Formatter.setLocaleFormat(LocaleFormat.SWISS);
      checks.run();
    } finally {
      TimeZone.setDefault(zone);
      Locale.setDefault(Locale.Category.FORMAT, locale);
      Formatter.setLocaleFormat(original);
    }
  }

  @Test
  void localeSelection() {
    inUTC(
        () -> {
          var f = new Formatter();
          var instant = Date.from(Instant.parse("2024-02-29T13:05:07Z"));
          for (var mode :
              List.of(LocaleFormat.EUROPEAN, LocaleFormat.AMERICAN, LocaleFormat.SWISS)) {
            Formatter.setLocaleFormat(mode);
            String shortDate = mode == LocaleFormat.SWISS ? "29.02.24" : "29/02/24";
            assertEquals(shortDate, Formatter.formatDate(instant));
            assertEquals(shortDate, Formatter.formatDateTimeShort(instant));
            assertEquals("13:05", Formatter.formatTime(instant));
            assertEquals(
                (mode == LocaleFormat.SWISS ? "29.02.2024" : "29/02/2024") + " 13:05:07",
                Formatter.formatDateTime(instant));
            assertEquals(PIN ? LocaleFormat.SWISS : mode, f.getLocaleFormat());
            assertEquals(PIN ? LocaleFormat.SWISS : mode, new Formatter().getLocaleFormat());
          }
        });
  }

  @Test
  void datePrecision() {
    inUTC(
        () -> {
          String[][] pairs = {
            {"2024", "2024-01-01T00:00:00Z"},
            {"02.2024", "2024-02-01T00:00:00Z"},
            {"29/02/24", "2024-02-29T00:00:00Z"},
            {"29.02.2024 13:05", "2024-02-29T13:05:00Z"},
            {"29.02.2024 13:05:07", "2024-02-29T13:05:07Z"}
          };
          // A parse exactly on a UTC second can mask the stale millisecond.
          // Repeat across a clock tick even if all first-pass values were exact.
          for (int pass = 0; pass < 2; pass++) {
            if (pass == 1) {
              long start = System.nanoTime();
              while (System.nanoTime() - start < 2_000_000L)
                java.util.concurrent.locks.LockSupport.parkNanos(500_000L);
            }
            for (var pair : pairs) {
              long expected = Instant.parse(pair[1]).toEpochMilli();
              long actual = Formatter.parseDateTime(pair[0]).getTime();
              if (PIN) assertTrue(actual >= expected && actual < expected + 1000);
              else assertEquals(expected, actual);
            }
          }
        });
  }

  @Test
  void cleanDates() {
    inUTC(
        () -> {
          assertEquals("29.02.24", Formatter.cleanDate("29.02.2024"));
          assertEquals(
              Date.from(Instant.parse("2024-02-29T00:00:00Z")), Formatter.parseDate("29.02.2024"));
          assertEquals("29.02.2024", Formatter.cleanDateTime("29/02/24"));
          assertEquals("2024", Formatter.cleanDateTime("01.01.2024"));
          assertEquals("02.2024", Formatter.cleanDateTime("01.02.2024"));
          assertEquals("29.02.2024 13:05", Formatter.cleanDateTime("29.02.2024 13:05"));
          assertEquals(
              "29.02.2024 13:05:07",
              Formatter.format(Date.from(Instant.parse("2024-02-29T13:05:07Z"))));
          assertEquals("2025", Formatter.cleanDateTime("31.12.2024 23:60"));
          assertEquals("", Formatter.cleanDate("bad"));
          assertEquals("", Formatter.cleanDateTime("bad"));
          for (String input :
              List.of("bad", "10:00", "2019.12.07.01", "2024 02", "1.2.24 10:20:30:40"))
            assertNull(Formatter.parseDateTime(input));
          assertNull(Formatter.cleanDate(null));
          assertNull(Formatter.cleanDateTime(null));
          assertEquals("", Formatter.formatDate(null));
          assertEquals("", Formatter.formatTime(null));
          assertEquals("", Formatter.formatDateTime(null));
          assertEquals("", Formatter.formatDateTimeShort(null));
          assertTrue(Formatter.formatYYYYMMDD().matches("\\p{Nd}{8}"));
        });
  }

  @Test
  void fixedDurations() {
    assertEquals(1000000L, NANO_MS);
    assertEquals(1000000000L, NANO_SECOND);
    assertEquals(1000L, MS_SECOND);
    assertEquals(60000L, MS_MINUTE);
    assertEquals(3600000L, MS_HOUR);
    assertEquals(86400000L, MS_DAY);
    assertEquals(2592000000L, MS_MONTH);
    assertEquals(31536000000L, MS_YEAR);
    assertArrayEquals(new long[] {60000, 300000, 1800000, 3600000}, ARR);
    long full =
        Duration.ofDays(367).plusHours(3).plusMinutes(4).plusSeconds(5).plusMillis(6).toMillis();
    var value = new TimeDelta(full);
    assertEquals("1 Year 2 Days 3 Hours 4 Minutes 5 Seconds", value.toString());
    assertEquals("1 Year 2 Days 3 Hours", TimeDelta.toString(full));
    assertEquals("1 Year 2 Days", TimeDelta.toStringPrec2(full));
    var delta = new TimeDelta(PRECISION_MS);
    assertEquals("1 Year 2 Days 3 Hours 4 Minutes 5 Seconds 6 Millisec", delta.format(full));
    delta.setPrecision(PRECISION_MINUTES);
    assertEquals("1 Year 2 Days 3 Hours 4 Minutes", delta.format(new Date(full)));
    assertEquals(
        "1 Year 2 Days 3 Hours 4 Minutes", new TimeDelta(full, PRECISION_MINUTES).toString());
    assertEquals("0 Millisec", TimeDelta.toString(0));
    assertEquals("1 Millisec", TimeDelta.toString(1));
    assertEquals("1 Second", TimeDelta.toString(1000));
    assertEquals("1 Minute", TimeDelta.toString(60000));
    assertEquals("1 Minute  1 Millisec", TimeDelta.toString(60001));
    assertEquals("1 Minute", TimeDelta.toStringPrec2(60001));
    assertEquals("1 Hour 1 Second", TimeDelta.toString(3601001));
    assertEquals("1 Hour", TimeDelta.toStringPrec2(3601001));
    assertEquals("1 Day 1 Minute", TimeDelta.toString(86460000L));
    assertEquals("1 Day", TimeDelta.toStringPrec2(86460000L));
    assertEquals("2 Years", TimeDelta.toString(63072000000L));
    assertEquals("", new TimeDelta(250L).toString());
  }

  @Test
  void distantInstants() {
    long past = Instant.parse("1900-01-01T00:00:00Z").toEpochMilli();
    long future = Instant.parse("2500-01-01T00:00:00Z").toEpochMilli();
    assertTrue(TimeDelta.isOlderThanMilliseconds(past, 1000));
    assertFalse(TimeDelta.isOlderThanMilliseconds(future, 1000));
    assertTrue(TimeDelta.isOlderThanHours(past, 72));
    assertFalse(TimeDelta.isOlderThanHours(future, 72));
    assertTrue(TimeDelta.isOlderThanDays(past, 30));
    assertFalse(TimeDelta.isOlderThanDays(future, 30));
    assertTrue(TimeDelta.isOlderThanOneWeek(past));
    assertFalse(TimeDelta.isOlderThanOneWeek(future));
  }
}
