# Command parameters, formatting and duration units

[CommandFormatTest](../validation/java/src/test/java/CommandFormatTest.java)
uses private temporary file paths and isolated locale changes. Dates with
expected instants are interpreted in UTC under the root formatting locale.
The previous time zone, formatting locale and Formatter mode are restored
in finally blocks.

## commandline-001 · parameter values

The parameter-line constructor is documented with quoted values. A key
and its value are separated by the first equals sign. With
`query="C=O"; n=2` the pin keeps only C. Parsing that text yields one
carbon and no bond. Formaldehyde requires a carbon, an oxygen and one
double bond. Multiple equals signs, an unquoted alkene and a separate
integer distinguish the assignment delimiter from later characters.
The array constructor keeps the complete value.

The proposed split limit of two also preserves an unquoted empty field
where the pin throws an index exception. A quoted empty value already
works. Parameter separator regexes and quote removal stay unchanged.
The DescriptorHandlerFlexophore caller uses numeric parameters and
`getAsBoolean` for SingleConfQuery. The FractalDimensionMoleculeMain
caller accepts path arguments. Neither is claimed to pass a SMILES
parameter through the affected constructor.

The boolean default overload checks presence, including a bare flag.
An explicit false value returns false through `getAsBoolean` but true
through the presence-based overload. This difference is characterized
without changing the convention. Other controls check sorted keys,
duplicate handling, count and list parsing, integer width and missing
or incorrectly typed file arguments.

## formatter-001 · date mode and precision

- Switching the shared formatters to European changes the printed leap
  day to 29/02/24. Both existing and new instances still report Swiss.
  The proposal records the chosen mode with the shared formatters.
  All existing patterns are retained, including identical European
  and American patterns.
- A calendar initialized from the clock retains its milliseconds when
  only seconds and larger fields are assigned. The test covers year,
  month, date, minute and second precision against literal ISO instants.
  The observation accepts the range from the specified second through
  its last millisecond. The correction requires the exact instant. No
  test requires the clock to have a particular nonzero remainder.
  Lenient rollover at 23:60 and two-digit year handling are unchanged.

The examples target Java 8. The parser output changed from C and 2 to
C=O and 2. The date example reported SWISS and printed 29/02/24 with
a variable millisecond field. The correction reported EUROPEAN, printed
the same date and gave zero milliseconds. No existing internal caller
of these two date APIs was identified. Shared date formatters still
require synchronization by concurrent users.

## Controls and verification

Exact binary fractions exercise half-up rounding, grouping and decimal
precision under US, German and Turkish formatting locales. The current
date convenience method is checked only for eight decimal digits.
TimeDelta uses fixed units of 30 days per month and 365 days per year.
Durations are constructed independently with java.time.Duration. The
age methods use widely separated fixed instants in 1900 and 2500.
Precision boundaries, zero units, whitespace and omitted subsecond
values preserve observed Java output. The three-minute conformer
timeout uses the same millisecond minute constant.

JUnit Console with assertions and `-c CommandFormatTest` passed 10/10
with baseline expectations on pin `8b796f0e`, comparison `4a80692d`
and combined `f161e104`. The separate `PIN = false` suite passed
10/10 on each with both changes. On these runs the unpatched builds
passed 7/10 under correction expectations. The comparison with only
the parser change passed 8/10 and only the date changes passed 9/10.
The patches affect separate source files.

On pin and the corrected combined build, German (Switzerland) with
Europe/Zurich and Turkish with Asia/Tokyo each passed 10/10. Adding
IOCLTest, FractalDimensionTest and FlexMatchTest.settings gave 36/36
on both builds with no skips.

For central integration the precision panel runs twice, with a minimum
two-millisecond interval between passes. This reduces the possibility
that an entire set of calls happens to coincide with a second boundary
on the reference. No millisecond value is predicted from execution time.
