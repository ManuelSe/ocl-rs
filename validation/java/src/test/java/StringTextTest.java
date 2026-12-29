import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.IOCL;
import com.actelion.research.util.StringFunctions;
import java.awt.Point;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.regex.PatternSyntaxException;
import org.junit.jupiter.api.Test;

class StringTextTest {
  @Test
  void records() throws Exception {
    String text = "> <ID>\r\nATP\r\n\r\n$$$$";
    var original = new StringBuilder(text);
    String expected = "> <ID>\nATP\n\n$$$$";
    assertEquals(expected, StringFunctions.removeCharacter(text, '\r'));
    assertEquals(expected, StringFunctions.removeCharacter(original, '\r'));
    assertEquals(text, original.toString());
    assertEquals(3, StringFunctions.countOccurence(text, '\r'));
    try (var in = new ByteArrayInputStream(text.getBytes(StandardCharsets.US_ASCII))) {
      for (String line : List.of("> <ID>", "ATP", "", "$$$$"))
        assertEquals(line, IOCL.readLine(in));
      assertEquals(0, in.available());
    }
    var map = StringFunctions.toHashMap(" ID \" 11\nignored\nformula \" C2 H6\nID \" 12", "\\n");
    assertEquals(Map.of("ID", "12", "formula", "C2 H6"), map);
  }

  @Test
  void regexSpans() {
    String text = "C12H22O11";
    String number = "[0-9]+";
    var ranges = List.of(new Point(1, 3), new Point(4, 6), new Point(7, 9));
    assertEquals(ranges, StringFunctions.match(text, number));
    assertEquals(ranges.get(0), StringFunctions.matchFirst(text, number));
    assertEquals(ranges.get(0), StringFunctions.getStartEnd(text, number));
    assertEquals("12", StringFunctions.getStringFromRegEx(text, number));
    assertEquals("12", StringFunctions.extract(text, number));
    assertEquals("CH22O11", StringFunctions.extractInverse(text, number));
    assertTrue(StringFunctions.isRegexInString(text, "H22"));
    assertFalse(StringFunctions.isRegexInString(text, "N"));
    assertNull(StringFunctions.matchFirst(text, "N"));
    assertNull(StringFunctions.getStartEnd(text, "N"));
    assertNull(StringFunctions.getStringFromRegEx(text, "N"));
    assertTrue(StringFunctions.match(text, "N").isEmpty());
    assertEquals("", StringFunctions.extract(text, "N"));
    assertEquals("", StringFunctions.extractInverse(text, "N"));
    assertEquals(
        List.of(new Point(0, 0), new Point(1, 1)), StringFunctions.match("CO", "(?=[CO])"));
    assertThrows(PatternSyntaxException.class, () -> StringFunctions.match("CO", "["));
    assertEquals("C\\(O\\)\\+\\*", StringFunctions.escapeDanglingMetaCharacters("C(O)+*"));
  }

  @Test
  void tokenBoundaries() {
    assertEquals(List.of("C", "N", "O"), StringFunctions.getTokenized(", C ;; N,O,", ",;"));
    assertEquals(
        List.of("", "C", "", "O", ""),
        StringFunctions.getTokenizedBySeperatorRegex("| C || O |", "\\|"));
    assertEquals(List.of(" C "), StringFunctions.getTokenizedBySeperatorRegex(" C ", ";"));
    assertEquals(
        List.of("C", "N", "O"), StringFunctions.getTokenizedBySeperatorRegex("C::N::O", "::"));
    assertEquals(List.of("C", ":N"), StringFunctions.splitIncludeSEP("C:N:O", ":"));
    assertTrue(StringFunctions.splitIncludeSEP("CO", ":").isEmpty());
    assertEquals(
        List.of("C O", "", "N"), StringFunctions.getTokenizedQuoted("tag \"C O\" \"\" \"N\""));
    assertEquals(List.of("C O"), StringFunctions.getTokenizedQuoted("C O"));
    assertEquals(List.of("A"), StringFunctions.getTokenizedQuoted("\"A\" \"truncated"));
    var words = List.of("N", "CA", "C", "O", "CB");
    assertEquals(
        List.of("N CA C", "C O CB", "CB"), StringFunctions.getSplittedOverlappingText(words, 3, 1));
    assertEquals(
        List.of("N CA", "C O", "CB"), StringFunctions.getSplittedOverlappingText(words, 2, 0));
  }

  @Test
  void literalWords() {
    String text = "Na+  Cl- Na 123";
    assertEquals(List.of("Na", "Cl", "Na", "123"), StringFunctions.getWordsFormatted(text));
    var unique = StringFunctions.getWordsFormattedUniqueLowerCase(text);
    assertEquals(3, unique.size());
    assertEquals(Set.of("na", "cl", "123"), Set.copyOf(unique));
    assertEquals("Na  Cl Na 123", StringFunctions.formatToCharactersAndDigits(text));
    assertEquals(3, StringFunctions.countWordInText("Na2SO4·10H2"));
    assertEquals(4, StringFunctions.countIntegerInText("Na2SO4·10H2"));
    assertEquals(2, StringFunctions.countIntegerInText("α−١٢.٢"));
    assertEquals("Na_Cl-_Na_123", StringFunctions.format(text));
    assertEquals("Na:Cl-:Na:123", StringFunctions.format(text, ':'));
    assertEquals("C O!", StringFunctions.formatToPrintableCharactersOnly("C\t O\nα!"));
    assertEquals("A-X-B-X-C", StringFunctions.convertToValidFileNameCharacters("A/B:C"));
    assertEquals("C&#60;O&#62;&#34;&#945;", StringFunctions.encodeHTML("C<O>\"α"));
  }

  @Test
  void identifiers() {
    assertTrue(StringFunctions.isAllLetter("βNa"));
    assertFalse(StringFunctions.isAllLetter("N2"));
    assertTrue(StringFunctions.isAllUpperCase("ATP-1"));
    assertFalse(StringFunctions.isAllUpperCase("Na"));
    assertTrue(StringFunctions.isAllLowerCase("ala-1"));
    assertFalse(StringFunctions.isAllLowerCase("aN"));
    assertTrue(StringFunctions.containsUpperCase("1A"));
    assertFalse(StringFunctions.containsUpperCase("1a"));
    assertTrue(StringFunctions.containsLowerCase("2n"));
    assertFalse(StringFunctions.containsLowerCase("2N"));
    assertTrue(StringFunctions.isUpperAndLowerCase("Cl2"));
    assertFalse(StringFunctions.isUpperAndLowerCase("CO2"));
    assertTrue(StringFunctions.isAlphaNumeric('7'));
    assertFalse(StringFunctions.isAlphaNumeric('α'));
    assertTrue(StringFunctions.isAlphaNumeric("C6H6"));
    assertFalse(StringFunctions.isAlphaNumeric("Cl-"));
    assertTrue(StringFunctions.isCapitalizedWord("Na"));
    assertTrue(StringFunctions.isCapitalizedWord("O"));
    for (String s : List.of("", "ca", "HE", "Ca2"))
      assertFalse(StringFunctions.isCapitalizedWord(s));
    assertFalse(StringFunctions.isMissingParenthesis("C(C(=O)O)N"));
    assertTrue(StringFunctions.isMissingParenthesis("C(C(=O)O"));
    assertFalse(StringFunctions.isMissingParenthesis(")("));
  }

  @Test
  void commonRuns() {
    assertEquals(List.of("CC", "CCO", "CO"), StringFunctions.getAllSubStrings("CCO", 2));
    assertEquals(List.of("CC", "CCC"), StringFunctions.getAllSubStrings("CCC", 2));
    assertEquals("CO", StringFunctions.getMaximumOverlap(List.of("CCO", "NCO", "COO"), 2));
    assertEquals("", StringFunctions.getMaximumOverlap(List.of("CCC", "NNN"), 1));
    // The overlap search compiles candidates as regular expressions.
    assertEquals("N.C", StringFunctions.getMaximumOverlap(List.of("N.C", "N1C"), 3));
    assertThrows(
        PatternSyntaxException.class,
        () -> StringFunctions.getMaximumOverlap(List.of("[O-]", "O"), 1));
    for (String[] pair : List.of(new String[] {"C", "Cl"}, new String[] {"Cl", "C"})) {
      assertEquals("C", StringFunctions.min(pair[0], pair[1]));
      assertEquals("Cl", StringFunctions.max(pair[0], pair[1]));
      assertEquals("ClC", StringFunctions.getAppendedSorted(pair[0], pair[1]));
    }
    var cmp = StringFunctions.getComparatorLength();
    assertTrue(cmp.compare("C", "Cl") < 0);
    assertEquals(0, cmp.compare("Cl", "Na"));
    assertTrue(cmp.compare("ATP", "Na") > 0);
    var ids = new ArrayList<>(List.of("O", "C", "N", "C"));
    assertEquals("CCNO", StringFunctions.toSortedString(ids));
    assertEquals(List.of("C", "C", "N", "O"), ids);
  }

  @Test
  void sizeAndPermutation() {
    assertEquals(42, StringFunctions.sizeOf("ATP"));
    assertEquals(80, StringFunctions.sizeOf(List.of("ATP", "O")));
    assertEquals(40, StringFunctions.sizeOf("\uD83E\uDDEA"));
    for (int i = 0; i < 12; i++) {
      assertTrue(StringFunctions.getRandom(4, 5).matches("[a-z]{4}"));
      String source = "CC(O)C(=O)Cl";
      assertArrayEquals(
          source.chars().sorted().toArray(),
          StringFunctions.shuffle(source).chars().sorted().toArray());
    }
    assertThrows(IllegalArgumentException.class, () -> StringFunctions.getRandom(1, 1));
  }
}
