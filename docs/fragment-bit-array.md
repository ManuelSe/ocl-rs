# Fragment mask representation and text records

`FragmentBitArrayTest` covers `chem.properties.complexity.BitArray128`, its use by the [bond generator](fragment-generators.md), and the enclosing `FragmentDefinedByBondsIdCode` record. These Java observations are separate from any proposed corrections.

## Expectations

A mask has 128 possible positions. Position zero is the most significant bit of the first 64-bit word. Position 64 is the most significant bit of the second. The binary string, individual bit membership and two raw words are checked at each position. The expected size after the final bit is one plus the greatest selected index, or zero for the empty mask. The bit count is the cardinality. All 16,384 ordered singleton pairs exercise equality, overlap, union, duplicate addition and removal of a lower bit.

Copying must preserve both words and their associated size. The destination pool index remains its own. Changed words require recalculating the cached hash using the standard factory. No algorithm for calculating that value is evaluated. The fragment record's copy constructor shares the underlying bit array, while the frequency is copied by value. That ownership behavior is recorded without inferring a deep-copy requirement.

A 128-bond path provides a physical mask check. Each of its 127 adjacent pairs is visited once from each end. Direct membership confirms exactly two bits in all 254 returned masks. On the pin, adding the lower bond to a copied higher bond leaves 127 of the masks with a count of one.

## Findings awaiting review

* **bitarray-001** — `copyIntoThis` omits the size. In addition, clearing the highest bit increases the scan index until signed overflow, and replacing either raw word leaves size and cache state unchanged. The draft copies the size and derives it from the words after a highest-bit removal or word replacement. A bounded subclass catches the first out-of-range probe during routine tests. The unmodified class was also exercised directly in the example. Clearing 127 from {0, 127} left 0 present but reported a count of zero.
* **bitarray-002** — `write2String` appends the size as a character. With lengths 0–128, 119 records throw a number format exception. The ten characters for sizes 48–57 are silently read as 0–9. The proposed integer conversion produces the decimal field the existing reader expects. Numeric input is tested independently, including a following field, signed endpoints and a complete wrapped record. Existing malformed records are not repaired.
* **bitarray-003** — `FragmentDefinedByBondsIdCode.parseString` continues past EOF if the tab delimiter is absent. A guard rejects a second EOF read on empty and truncated input through both public read paths. The draft throws `EOFException` at the first EOF. Empty delimited IDs and complete records remain accepted.

## Verification

Maven `-Dtest=FragmentBitArrayTest` passed eight tests with no skips. JUnit passed twice on 8b796f0e and once on each of 2026.12.2 and 4a80692d. A temporary copy switches the committed `PIN` observations to corrected expectations. On all three unchanged versions exactly `sizeTransitions`, `generatedPairs`, `outputLength` and `missingDelimiter` fail. The first draft resolves both size-related tests, and the two remaining drafts resolve one each in isolation. Combined pin and snapshot checks passed all eight.

The three Java 8 examples passed their expected observations over 18 runs on unchanged, isolated and combined builds. Adjacent fragment, MCS, graph-state and MMP checks passed all 39 tests on the pin and combined pin build. With all four generator and three mask corrections applied together, the 16 tests in the two focused suites passed.
