# Mapped isotopes in external reaction and molecule records

[RDIsotopeTest](../validation/java/src/test/java/RDIsotopeTest.java)
uses hand-written RDfile, RXN and molfile records. No vendor structures or
third-party datasets were imported. Record syntax and continuation rules
follow [CTfile Formats, December 2011, pp. 85–87](https://www.wincept.eu/toxlab/pdf/ctfile.pdf#page=85).
Run `python3 scripts/project.py test-java` after registration. The 16
tests retain observed behavior at the pin. The seven proposed corrections
are held separately for review.

## Independent stereo checks

The model is chlorofluoromethane with one H replaced by D. The centre
is at the origin, Cl at (−1, 1), F at (−1, −1) and D at (1, 0). The
remaining H is implicit. The priority order is Cl, F, D, H. With the
C–Cl wedge pointing towards the viewer the first three groups trace a
counterclockwise path with H behind, giving S. A hashed bond gives R.
The parity expected for the current atom indices is adjusted by the
number of inversions among the three explicit neighbours. After CIP
helper generation the tests also check absolute stereo, neutral charge,
single bonds, isotope mass and the four sparse atom maps on both sides.

The two RXN versions, 24 atom orders, six bond orders and four choices
of the two wedges give 1,152 inputs. The product uses the complementary
permutation index. Both retention and inversion are synthetic record
tests with no claim about a reaction mechanism. There is no encoded
reaction shortcut in the inputs. V2000 uses `M  ISO` and the chiral
flag. V3000 uses `MASS` and the absolute stereo collection. Substitution
by T preserves the priority order. With ordinary H the two hydrogen
ligands become indistinguishable and the centre loses its parity despite
the wedge. Deliberately wrong mass and hand expectations must fail.

Both RXN writers were checked on D and T from both input formats.
Outputs were read through the connection tables with the embedded code
ignored and through the normal RDfile path. All of these chemical
checks passed unchanged. UTF-8 with a BOM, CRLF, distinct file and
reader constructors, repeated fields and truncated records are also
covered.

## Record handling

The [pinned parser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/RDFileParser.java)
targets non-hierarchical records. The GUI uses reaction lookahead before
reading a structure. Field discovery selects a reader at each record.
A registry-only record can legitimately return a null structure while
providing fields and a registry number.

| Candidate | Pinned observation | Independent expectation and scope |
| --- | --- | --- |
| rdfile-001 | Bare `$MFMT` throws on substring extraction. Inline numbers are misread on molecules and lost on reactions. | Optional internal or external tags identify the embedded record. Absent numbers remain null. |
| rdfile-002 | Lookahead spells the external tags `$MEGEG` and `$REGEG`. A subsequent external record overwrites earlier fields. | `$MEREG` and `$REREG` each begin a record. |
| rdfile-003 | Each reader consumes following records of the other type. | Stop at either identifier. The grammar permits a choice per record, though the parser documentation describes homogeneous lists. Mixed input needs compatibility review. |
| rdfile-004 | Field discovery stops before collecting fields from a registration-only record. | Count completed records even when no structure is embedded. Stop on a failed read or unidentified null result. |
| rdfile-005 | The number consumed so far is reported as the total. | Apply the documented −1 until all records have been read. Callers using a partial count as a progress indicator would see a change. |
| rdfile-006 | Text ends at its first physical line. The continuation marker is returned literally. | Keep line breaks except at a column-81 plus. Leave the following keyword available. Nested chemical data and wrapped identifiers are outside this check. |
| rdfile-007 | A header I/O exception leaves `hasNext()` true and clearing the uninitialized field map throws. | Match failed initialization through file constructors. Preserve the supplied reader on this path and support a retry after an interruption immediately following a registry number. |

## Verification

The matrix compares pin `8b796f0`, release 2026.12.2 (`fca222e`) and
snapshot 2026.12.3 (`4a80692`). On each build the unmodified parser
matches all recorded observations. The corrected expectations expose
exactly seven differences. Each isolated change removes only its own
difference. All corrected expectations pass together. Applying the
patches in reverse order gives identical source. Each PR example was
compiled for Java 8 and executed before, after the individual change
and with the complete set.

A supplementary stress run reads 16 alternating registry records with
each buffer size from 1 through 64, LF, CR or CRLF, and a present or
absent final terminator. All 6,144 records per build retain their
identifiers and both fields. A column-81 join is followed by a literal
dollar sign, a blank line and an indented line. The scan limit was
checked at 1, 1,023, 1,024, 1,025 and 2,049 records. These checks
motivated allowing an extra character for CRLF in lookahead and
preserving the stop on an unidentified row during field discovery.

Focused JaCoCo 0.8.13 on the pin reached 16 of 16 parser methods,
129 of 135 lines and 75 of 84 branches. Injection of a one-off read
error covers each of the three initialization lines and both
registration paths after initialization. Recovery from an arbitrary
failure midway through an embedded structure is outside this panel.

Initial integration exposed a mismatch between the parameterized
JUnit display name of a method with an injected temporary directory
and the case inventory. The directory is now injected as a field.
The 14-test panel passed `python3 scripts/project.py verify` after
this change. The repeat with both I/O tests also passed, covering 863
tests and 119 previously registered differences in the worktree while
the seven proposed corrections were checked separately. Rust remains
blocked.
