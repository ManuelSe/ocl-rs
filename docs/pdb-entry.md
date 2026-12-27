# PDB entry metadata and record parsing

[PdbEntryTest](../validation/java/src/test/java/PdbEntryTest.java) covers the
[PDB reader](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/pdb/parser/PDBFileParser.java),
entry properties, model cursor and atom records. It complements the
[residue audit](pdb-audit.md) and [assembly tests](pdb-assembly.md).
Run `python3 scripts/project.py test-java` after inventory integration.
All examples use synthetic records. Short metadata payloads exercise
routing and setters without claiming fully validated archive entries.

## Independent controls

The [wwPDB title section](https://www.wwpdb.org/documentation/file-format-content/format33/sect2.html)
defines separate split identifiers and caveats. The date field uses
English month codes. Test the same fixed columns under three format
locales, locking and restoring the prior setting. Compare parsed dates
at local midnight, without assuming a UTC offset. A short header may
supply classification alone. Direct updates of unrelated properties
must preserve every value.

The [primary structure section](https://www.wwpdb.org/documentation/file-format-content/format33/sect3.html)
distinguishes an ordinary database reference from its two-line extended
form. Check both types together, two pairs without ordinary references,
and the original spacing behaviour for consecutive ordinary rows.
For the [transformation records](https://www.wwpdb.org/documentation/file-format-content/format33/sect8.html)
use two triplets with distinct serials and translations. Each row list
must retain both serials in order. Also check one triplet and the
neighbouring ORIGX and SCALE fields.

Verify continuation order and keyed lookups for HETNAM, HETSYN, FORMUL
and SITE. Identifier lists are sorted copies. The raw name map, atom
list and date remain shared objects in Java. The resolution string is
extracted separately. General REMARK text parsing is disabled upstream.
The comparison for absent maps does not enable it.

For [coordinates and models](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)
check five-digit serials, a negative residue number, distinct insertion
codes, occupancy and signs on all three Cartesian coordinates in Å.
TER flags the last input atom before serial sorting. The pin ignores
ANISOU while the public record setter retains an explicitly supplied
string. With no occupancy or element columns in a short record, Java
defaults occupancy to one and infers the element from the first letter
of the trimmed atom name.

A two-model input keeps the first MODEL text and the NUMMDL count.
ModelParser passes through both ENDMDL markers to the first trailer
record. Its TreeSet retains the first occurrence of a repeated serial.
Different serials survive together even across models. These are
observations of the current flat representation. They do not establish
a policy for choosing or preserving complete ensembles.

## Pending differences

The tracked `PIN` branch records observations. A separate copy with
`PIN` false checks these proposed outcomes.

| ID | Test | Observation and proposed change |
| --- | --- | --- |
| pdb-013 | caveat | CAVEAT overwrites SPLIT. Route its payload to the existing caveat field. |
| pdb-014 | extendedReferences | DBREF1 and DBREF2 match the shorter prefix. Route tagged extended rows to their dedicated list and preserve the ordinary format. |
| pdb-015 | localizedHeader | French and German formats lose both date and ID for 03-MAY-23. Use an English date formatter. |
| pdb-016 | matrixTriplets | Later operators replace all earlier rows. Append further runs to each row list. |
| pdb-017 | absentMaps | Formatting and optional lookups can throw on an absent section. Return empty ID lists and null values for unavailable keys. Preserve the raw map getter. |
| pdb-018 | ownedStreams | The file overload leaves its reader open. Close owned plain and gzip streams on success or failure. Keep externally supplied readers open. |

The extended-list representation keeps both record names so callers
can distinguish the two halves. This changes the ordinary list for
clients that currently rely on mixed rows. The stream check captures
the delegated reader and tests a read after parsing, then closes it
in cleanup. It requires neither descriptor counting nor garbage
collection. The deprecated network download path was not invoked.

## Evidence

On pin `8b796f0e`, release 2026.12.2 and snapshot `4a80692d`, the 19
tests were run with original and corrected expectations on unmodified,
individual and combined builds. The corrected suite differed in six,
five and zero tests respectively. The original suite differed in zero,
one and six. The precise test names were compared and reversed patch
order gave identical sources. The PR examples were checked on the
same three versions before, individually and in combination. The 32
prior PDB tests passed with the combined changes on the pin.

Focused JaCoCo on the original pin covered all 112 PDBFileEntry
methods and 205/221 lines, all 26 AtomRecord methods and 50/50 lines,
51/52 ModelParser lines and 272/301 PDBFileParser lines. Remaining
work includes full ensemble and mmCIF correspondence and external
archive validation.

The first integration run rejected the method name of a test with
a temporary-directory argument. After moving the temporary directory
to an instance field and adding independent property updates,
`python3 scripts/project.py verify` passed with 609 branch-local tests
and 119 prior differences before central registration. Rust remains
blocked.
