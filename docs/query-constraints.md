# Query editing and fragment targets

These cases extend the [query editor checks](query-editor.md). They use
locally constructed molecules, actual Swing selectors in an in-memory
dialog host, and the direct and indexed Java search paths. No operating
system clipboard or desktop interaction is involved.

## Excluded electronegative neighbours

`ExcludedNeighbourTest` builds a carbon with fluorine in an exclude group.
Fluorine bonded to this carbon is forbidden in a match. It cannot count
as a required electronegative neighbour. On the pin, applying either
“exactly 0” or “at least 1” for the electronegative neighbour count leaves
the field unrestricted. The error persists through IDCode conversion.

| Target | Pinned result for both choices | Exactly 0 expected | At least 1 expected |
| --- | --- | --- | --- |
| Methane | yes | yes | no |
| Methanol | yes | no | yes |
| Methanediol | yes | no | yes |
| Fluoromethane | no | no | no |
| Fluoromethanol | no | no | no |

Pending queryeditor-002 adjusts the editor's count for exclusions.
Controls include chlorine as a required neighbour, two excluded atoms,
a non-electronegative exclusion and an atom bridge. A multiple selection
applies the same minimum to both carbons in F–C–C–F with both fluorines
excluded. The result is checked from either edited carbon. Ethylene glycol
qualifies, ethanol does not. Separate controls preserve reaction parity
hints while editing the selected carbons' hydrogen counts.

### Interaction with queryeditor-001

For each of the options 1–2, 1–3 and 2–3, call the upper bound H. Draw
carbon with one excluded F and either H−1 or H required chlorines. Test
against carbon with H and H+1 chlorines and against a fluorinated control.
In this additional six-case probe, all valid upper boundaries matched
and the fluorinated controls were rejected.

| Editor changes | Extra matches at H+1 |
| --- | ---: |
| Unchanged pin, parent or release | 6 |
| Only queryeditor-001 | 3 |
| Only queryeditor-002 | 3 |
| Both | 0 |

The first correction includes the exact upper boundary while the second
removes the excluded neighbour from the count. Union36a already includes
the first correction and changed from three extra hits to zero when the
second was applied. The two patches touch separate lines. An unrelated
mixed selection requesting zero ring bonds on an atom already drawn in a
ring can yield an unsatisfiable query. Intended handling of that conflicting
input remains unclear and no change is proposed.

## Explicit oxidation constraints on both fragments

`FragmentOxidationTest` builds single-carbon fragments with the five
explicit oxidation states −4, −2, 0, +2 and +4. For two explicit fields
the independent expectation is equality, including identity with a decoded
copy. These are attainable carbon states. In the same order the ordinary
molecule controls are methane, methanol, formaldehyde, formic acid and
carbon dioxide. Each C–H bond contributes −1 and each unit of C–O
bond order contributes +1.

On the pin, the assigned target field survives encoding. Calculation on
the incomplete single-atom graph gives zero in all five cases. The zero
query accepts all five targets and every other query rejects all five.
Eight of the 25 pairs therefore disagree with equality. Pending
substructure-005 compares the explicit fields before using the ordinary
calculation. SubstructureFilter, SSSearcherWithIndex and its index bypass
are covered. A different element at the same oxidation state remains
a mismatch.

The target can itself be a fragment, a mode addressed previously in
SSSearcher by upstream commit 3fd028e0. For fragment targets without a
state the pin's existing calculation is retained as a compatibility
observation. This is not a claim that calculated oxidation on a partial
graph predicts the completed structure. The underlying
[oxidation calculation](oxidation-states.md) is unchanged.

## Verification

Headless `Evidence` resolved 32 distinct signatures across nine
parameterless tests. `Challenge` with assertions passed the observations
twice on 8b796f0e and once each on release fca222ea, parent 4a80692d
and union36a on f69af0e17. Five corrected expectations failed on the
unchanged parent. Both patches applied without fuzz and compiled with
`javac --release 8`. The five editor and four oxidation checks passed
on their respective corrected builds and all nine passed jointly on
each baseline. The two examples were run before and after their isolated
fixes on all four. All 18 checks from this and the earlier query panel
passed together with all four changes on each build.

The two new changes on the pin passed 413 previous checks selected by
`.*(Search|Editor|Substructure|Reaction|Query|Atom|Ring|Match|Subgraph|Oxidation|Smarts).*Test`.
The separate excluded-ring case was already corrected by indexed-005 in
union36a. No additional candidate is needed for that case. Independent
review of the new proposals is pending.
