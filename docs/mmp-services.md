# Matched molecular pair services

Nine MmpServiceTest methods exercise a synthetic version 1.1 file. Butan-1-ol
and 1-chlorobutane share a four-carbon key. Each cut is marked by atom 142
with custom label `#`. Fingerprint fields repeat their parent fragment to
force exact matches through level six. This isolates service behavior from
fingerprint generation. Two names for the alcohol give three rows for two
structures. Its A/B measurements are (1,2) and (3,4). The chloride has
(5,9), so the first example differs by (4,7) and the mean by (3,6).

| Finding | Independent check |
| --- | --- |
| mmp-005 | Column B must remain accessible when A has no optional long name. Lookup throws on A. |
| mmp-006 | The target ID identifies the chloride but its label names the alcohol. |
| mmp-007 | Each DWAR heading needs a cell. Unknown properties add unmatched headings in all three exports. Skip absent fields as the row writer does. |
| mmp-008 | JSON decoding must recover names containing quotes, backslashes and control characters. Raw insertion breaks that round trip. |
| mmp-009 | Changing the formatting locale to German splits decimal values and corrupts the JSON average. Restore the initial locale in a finally block. |

Control cases include a missing key, property metadata, short and long names,
size filters and aligned exports. Both suites were run on the pin, release,
snapshot, five individual fixes and the combined candidate. Each isolated
change flipped only its own comparison. In a separate Python JSON decoding
probe, 5 of 16 cases were correct on the pin and snapshot, 15 with escaping
alone, 6 with numeric formatting alone and 16 with both. The fixed layout
does not cover other file versions, legacy thresholds, truncation,
locale-dependent DWAR numbers, nonfinite input or virtual missing values.
