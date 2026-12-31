# Java validation progress through the carbonyl panel

This comparison starts from [4b90540](https://github.com/ManuelSe/ocl-rs/commit/4b90540).
Both runs use the same reference pin. The counts measure different
kinds of evidence. They are not additive. No release completion
percentage has been defined. The [gate](../validation/gate.json)
requires independent scientific review and other evidence.

| Measure | Start | Carbonyl panel |
| --- | ---: | ---: |
| Passing JUnit methods | 3,237 | 3,347 |
| Targeted mutants caught | 153 | 182 |
| Public methods and constructors entered | 8,517 | 8,621 |
| Explicitly called and entered | 8,052 | 8,153 |
| Dependency groups entered | 573 | 582 |
| Groups with every callable both explicitly called and entered | 321 | 331 |
| Independently signed off components | 0 | 0 |

## What changed inside each domain

Compare the groups in the two local scope reports. The first four
columns show net gains. The last column gives the number of callable
declarations still missing either an explicit test call or an entry
probe. These include abstract declarations, inherited calls and
isolated child processes. Investigate each before classifying it as
untested. Line and branch counts include timing-dependent paths.

| Domain | Entered | Called and entered | Lines | Branches | Still missing either |
| --- | ---: | ---: | ---: | ---: | ---: |
| coordinates | 0 | 0 | 0 | 4 | 29 |
| depiction | 0 | 0 | 13 | 8 | 8 |
| docking | 0 | 0 | 110 | 66 | 28 |
| formats | 0 | 0 | 22 | 32 | 90 |
| graph | 0 | 0 | 0 | 3 | 11 |
| identity | 0 | 0 | 69 | 84 | 17 |
| interface | 22 | 18 | 123 | 50 | 1145 |
| math | 29 | 22 | 198 | 82 | 279 |
| mechanics | 0 | 0 | 0 | 0 | 27 |
| models | 0 | 0 | 21 | 13 | 133 |
| reactions | 0 | 0 | 1157 | 809 | 57 |
| search | 0 | 0 | 0 | 0 | 83 |
| shape | 0 | 0 | 0 | 0 | 24 |
| support | 53 | 61 | 800 | 408 | 184 |
| Total | 104 | 101 | 2513 | 1559 | 2115 |

All 101 additional direct-call and entry matches are in interface,
math and support. By contrast, the reaction tests reached 809
additional branches without adding a new callable to the overlap.
For example, distinct substituents and atom orderings can lead to
different outcomes inside the same reaction method. Count these
comparisons separately from the public API inventory.

The [method panel](method-panel.md) checks each mapped test against its
own execution window. The [dashboard](dashboard.md) tracks newer totals.
The [release criteria](project-brief.md#5-java-reference-validation-10)
continue to apply, including the corpus and scientific review requirements.
