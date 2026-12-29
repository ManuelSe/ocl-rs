# StringFunctions and compact flexophore text

The three test classes exercise 88 public signatures of
`com.actelion.research.util.StringFunctions` on pin `8b796f0e`. The
implicit utility constructor and the demonstration `main` remain open.
Source inspection found production calls in `MolDistHist`, `IOCL` and
the median reporting classes. Many other public methods have no internal
caller in this checkout. A Java observation for an unused helper is not
a proposed chemical convention.

## stringfunctions-001 · Delimiter bounds

`StringDelimiterTest` builds a compact flexophore with node text
`[(390*2,392) (391)]`. Its histogram has counts 12, 60 and 28 at bins
0, 31 and 79 respectively, with all other counts zero. The expected
counts and sum of 100 are supplied directly. Independent checks use
the node boundaries, half-open decimal spans, all 80 counts in the
parsed descriptor and complete text round-trip. The reader rejects
a short histogram and an unclosed node.

| Input | Java pin | Independent expectation |
| --- | --- | --- |
| `390)` through `nextClosing` | 3 | −1, no opener |
| `x]tail` from offset 3 | 1 | −1, no opener in search range |
| `390)` through `MolDistHist.read` | `[(390)]` | Existing missing-bracket error |
| Missing opening tag in `Aspirin</id>` | `irin` | Empty string |
| `</id><id>203</id>` | Substring exception | `203` |
| Quoted `ATP` with identical start and end delimiters | Substring exception | `ATP` |

A stack assigns closing positions to opening brackets independently
of the starting index. Generate every string of length 0 through 6
over the three symbols `C[]` and try every offset including the end.
There are 1,093 strings and 7,108 string/offset pairs. In 2,072 pairs,
no opener remains and an unmatched closer exists somewhere in the
string. The pin returns the first such closer, even before the search
offset. The independent expectation is −1 for all absent openers.
The tracked test distinguishes this observation from the proposed result.

In the pin the bracket scan starts at −1 + 1 when the opening character
is absent. The three-argument tag method similarly adds the tag length
before checking the position. Its Javadoc specifies an empty string for
missing tags. The indexed overload already returns empty for an absent
opener. Both methods can attempt reversed substring bounds.

The local proposal checks the opening position first. Both tag overloads
then search for the closing tag beyond the entire opening tag. The existing
`MolDistHist.readNodes` error path rejects the malformed examples. The tag
helpers have no direct production caller here. New rejections may affect
clients supplying incomplete text. General descriptor validation is outside
the proposal. Review remains pending.

## Numeric, token and layout controls

* `StringNumberTest` checks signed integer limits, overflow, interior
  empty fields, negative zero bits, scientific notation, non-finite
  doubles and malformed tokens. A symmetric integer bond matrix and a
  ragged matrix round-trip against independently written bracket records.
  Bit masks exercise both ends of 32-bit and 64-bit words. Hex encoding
  is tested within the two-digit character range only.
* The decimal controls fix and restore the format locale, checking
  German and US decimal marks, width, precision and entry separators.
  Both median reporting classes must produce the same independently
  laid out five-row table with 15-character labels and 7-character
  values. Numeric list, array, Boolean, byte and stack trace renderers
  are checked against literal examples.
* `StringTextTest` checks a CRLF field and record separator through
  `IOCL.readLine`, including an empty line and an unterminated last
  line. Further cases cover literal delimiter sets, regex separators,
  quote pairs, overlapping windows, duplicate keys, absent matches,
  zero-width matches, UTF-16 length estimates, classification, sorting
  and mutation. Randomness is checked only by length, alphabet and
  permutation invariants. No random output is stored.

## Utility behavior requiring care

These observations are kept separate from the proposed delimiter fix.
No production chemistry caller of these methods was found in the pin.

* `getMaximumOverlap` compiles substring candidates as regexes. Thus
  `N.C` matches `N1C`, and a candidate beginning with a lone opening
  square bracket can raise a pattern exception. Literal matching of
  arbitrary chemical notation is unverified.
* `toStringFormatted(int[][], String)` repeats smaller values during
  width adjustment. A two-row single-column matrix triggers an index
  error while scanning column widths. The bracketed `toString` and
  `getMatrixFromString` paths are distinct.
* `splitIncludeSEP` stops at the start of the final separator. The
  similarly named regex tokenizer includes the trailing field.
  The overlapping window test uses a positive step throughout.
  Equal window and overlap lengths would prevent loop progress and
  were excluded. Byte-array equality on arbitrary non-text bytes and
  Unicode beyond the tested encoding range remain unverified.

## Verification

Compile with `javac -proc:none` and select the three classes with
`java -ea -jar junit.jar execute` and one `-c` per class. All 20
parameterless tests passed twice on the pin and on release 2026.12.2,
parent `4a80692d` and combined baseline `174e89ac`. The separate
corrected tests passed with the delimiter patch on all four builds.
Against unchanged parent the corrected checks fail exactly
`absentOpener`, `shortBracketSequences` and `tagBounds`. Both delimiter
controls pass. The Java 8 reproduction printed the same results across
four builds before and after the isolated change. An additional 159
existing histogram, flexophore and formatting tests passed with the
patch on the pin. The inventory helper `Evidence` confirmed the 88
directly linked signatures.
